#!/usr/bin/env python3
"""Prepare ligands and retain molecules below the Vina cutoff in every configured conformation."""
import math
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from common import arguments, path, relative_path, work, read_csv, write_csv, all_targets_pass


def best_affinity(pose):
    for line in Path(pose).read_text().splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            value = float(line.split(":", 1)[1].split()[0])
            if math.isfinite(value):
                return value
    raise ValueError("No finite Vina affinity in output")


def export_pose(pdbqt, sdf):
    """Use Meeko's atom mapping/SMILES remarks to preserve bonds and pose coordinates."""
    from rdkit import Chem
    from meeko import PDBQTMolecule, RDKitMolCreate

    pose = PDBQTMolecule.from_file(str(pdbqt), poses_to_read=1, skip_typing=True)
    molecules = RDKitMolCreate.from_pdbqt_mol(pose)
    if len(molecules) != 1 or molecules[0] is None:
        raise ValueError("Cannot reconstruct exactly one mapped ligand from Vina pose")
    mol = molecules[0]
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(mol, confId=mol.GetConformer().GetId())


def dock_molecule(task):
    row, cfg = task
    mid, smi = row["mol_id"], row["smiles"]
    output = []
    options = cfg["vina"]
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from meeko import MoleculePreparation, PDBQTWriterLegacy

        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        params = AllChem.ETKDGv3()
        params.randomSeed = options["seed"]
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise ValueError("3D embedding failed")
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
        text, ok, error = PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(mol)[0])
        if not ok:
            raise ValueError(error)
        ligand = work(cfg, "ligands", mid + ".pdbqt")
        ligand.write_text(text)
    except Exception as e:
        return [
            {"mol_id": mid, "target": t, "status": "fail", "error": str(e)} for t in cfg["targets"]
        ]
    for tid, target in cfg["targets"].items():
        pose = work(cfg, "vina", tid, mid, "vina_out.pdbqt")
        record = {"mol_id": mid, "target": tid, "pose": relative_path(pose)}
        command = [
            str(path(options["binary"])),
            "--receptor",
            str(path(target["receptor"])),
            "--ligand",
            str(ligand),
            "--out",
            str(pose),
        ]
        for axis, value, size in zip("xyz", target["center"], target["size"]):
            command += [f"--center_{axis}", str(value), f"--size_{axis}", str(size)]
        for key, value in [
            ("cpu", options["cpu_per_job"]),
            ("exhaustiveness", options["exhaustiveness"]),
            ("num_modes", options["num_modes"]),
            ("seed", options["seed"]),
        ]:
            command += ["--" + key, str(value)]
        try:
            proc = subprocess.run(
                command, capture_output=True, text=True, timeout=options["timeout"]
            )
            pose.with_suffix(".log").write_text(proc.stdout + "\n" + proc.stderr)
            if proc.returncode:
                raise RuntimeError(proc.stderr[-500:] or proc.stdout[-500:])
            record["vina_score"] = best_affinity(pose)
            record["status"] = "ok"
        except Exception as e:
            record.update(status="fail", error=str(e))
        output.append(record)
    return output


def main():
    cfg = arguments(__doc__)
    candidates = read_csv(work(cfg, "primary_hits.csv"))
    rows = []
    with ProcessPoolExecutor(max_workers=cfg["vina"]["workers"]) as pool:
        for result in pool.map(dock_molecule, ((r, cfg) for r in candidates)):
            rows.extend(result)
    fields = ["mol_id", "target", "status", "vina_score", "pose", "error"]
    write_csv(work(cfg, "vina_results.csv"), rows, fields)
    if candidates and not any(row["status"] == "ok" for row in rows):
        raise RuntimeError(
            f"All Vina jobs failed. See vina_results.csv. First error: {rows[0]['error']}"
        )
    selected = select_docked(cfg, candidates, rows)
    source_fields = list(candidates[0]) if candidates else ["mol_id", "smiles"]
    more = [f"{name}_{t}" for t in cfg["targets"] for name in ["vina", "pose"]] + [
        "vina_worst",
        "vina_mean",
    ]
    write_csv(work(cfg, "docking_hits.csv"), selected, source_fields + more)
    print(f"Vina all-conformation pass: {len(selected)}/{len(candidates)}")


def select_docked(cfg, candidates, rows):
    passing = all_targets_pass(rows, cfg["targets"], "vina_score", cfg["vina"]["cutoff"])
    poses = {(r["mol_id"], r["target"]): r for r in rows}
    selected = []
    for row in candidates:
        mid = row["mol_id"]
        if mid not in passing:
            continue
        item = dict(row)
        for tid in cfg["targets"]:
            item[f"vina_{tid}"] = passing[mid][tid]
            item[f"pose_{tid}"] = poses[mid, tid]["pose"]
        item["vina_worst"] = max(passing[mid].values())
        item["vina_mean"] = sum(passing[mid].values()) / len(passing[mid])
        selected.append(item)
    return selected


if __name__ == "__main__":
    main()
