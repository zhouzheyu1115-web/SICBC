#!/usr/bin/env python3
"""Profile Vina poses with PLIP, retaining DNA as receptor and exact residue IDs."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from common import ROOT, arguments, path, work, read_csv, write_csv, write_json
from plip_helpers import pdbqt_model1_hetatms, extract_interactions


def build_complex(receptor, pose, destination):
    rec = [
        s
        for s in Path(receptor).read_text().splitlines()
        if s.startswith(("ATOM", "HETATM", "TER"))
    ]
    atom_serials = [int(s[6:11]) for s in rec if s.startswith(("ATOM", "HETATM"))]
    base = max(atom_serials, default=0)
    ligand = pdbqt_model1_hetatms(Path(pose))
    if not ligand or base + len(ligand) > 99999:
        raise ValueError("Empty ligand or PDB atom numbering exceeds the format limit")
    ligand = [f"HETATM{base+i:5d}" + s[11:] for i, s in enumerate(ligand, 1)]
    destination.write_text("\n".join(rec + ligand + ["END"]) + "\n")


def analyze_one(task):
    mid, tid, receptor, pose, directory, dna_receptor = task
    summary = {"mol_id": mid, "target": tid}
    try:
        sys.path.insert(0, str(ROOT / "vendor/PLIP"))
        from plip.basic import config
        from plip.structure.preparation import PDBComplex

        config.DNARECEPTOR = dna_receptor
        config.QUIET = True
        config.VERBOSE = False
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        complex_file = directory / "complex.pdb"
        build_complex(receptor, pose, complex_file)
        complex_obj = PDBComplex()
        complex_obj.output_path = str(directory)
        complex_obj.load_pdb(str(complex_file))
        complex_obj.analyze()
        sets = [
            (key, inter)
            for key, inter in complex_obj.interaction_sets.items()
            if key.startswith("LIG:Z:9000")
        ]
        if len(sets) != 1:
            raise ValueError("Expected exactly one analyzed LIG:Z:9000 binding site")
        key, inter = sets[0]
        rows = [
            {**r, "mol_id": mid, "target": tid, "ligand_id": key}
            for r in extract_interactions(inter)
        ]
        summary.update(
            status="ok", n_interactions=len(rows), sites=";".join(sorted({r["site"] for r in rows}))
        )
        write_json(directory / "summary.json", summary)
        return summary, rows
    except Exception as e:
        summary.update(status="fail", error=str(e))
        return summary, []


def main():
    cfg = arguments(__doc__)
    candidates = read_csv(work(cfg, "docking_hits.csv"))
    tasks = [
        (
            r["mol_id"],
            tid,
            str(path(t["plip_receptor"])),
            path(r[f"pose_{tid}"]),
            str(work(cfg, "plip", tid, r["mol_id"], "placeholder").parent),
            cfg["plip"]["dna_receptor"],
        )
        for r in candidates
        for tid, t in cfg["targets"].items()
    ]
    summaries, interactions = [], []
    with ProcessPoolExecutor(max_workers=cfg["plip"]["workers"]) as pool:
        for summary, rows in pool.map(analyze_one, tasks):
            summaries.append(summary)
            interactions.extend(rows)
    write_csv(
        work(cfg, "plip_summary.csv"),
        summaries,
        ["mol_id", "target", "status", "n_interactions", "sites", "error"],
    )
    write_csv(
        work(cfg, "plip_interactions.csv"),
        interactions,
        ["mol_id", "target", "ligand_id", "interaction_type", "site", "distance", "role"],
    )
    if tasks and not any(row["status"] == "ok" for row in summaries):
        raise RuntimeError(
            f"All PLIP jobs failed. See plip_summary.csv. First error: {summaries[0]['error']}"
        )
    print(f'PLIP analyzed {sum(r["status"] == "ok" for r in summaries)}/{len(tasks)} complexes')


if __name__ == "__main__":
    main()
