"""PDBQT/PLIP adapters reused from the local validated batch runner."""

from pathlib import Path



ELMAP = {
    "A": "C",
    "OA": "O",
    "NA": "N",
    "SA": "S",
    "HD": "H",
    "HS": "H",
    "Cl": "Cl",
    "CL": "Cl",
    "Br": "Br",
    "BR": "Br",
    "I": "I",
    "F": "F",
    "P": "P",
    "S": "S",
    "O": "O",
    "N": "N",
    "C": "C",
    "H": "H",
}

def pdbqt_model1_hetatms(pdbqt: Path, resname: str = "LIG", chain: str = "Z", resid: int = 9000) -> list[str]:
    """Convert first Vina MODEL to strict PDB HETATM lines (element in cols 77-78)."""
    lines: list[str] = []
    in_model = False
    serial = 0
    for ln in pdbqt.read_text().splitlines():
        if ln.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if ln.startswith("ENDMDL"):
            break
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        try:
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
        except Exception:
            toks = ln.split()
            x, y, z = float(toks[-6]), float(toks[-5]), float(toks[-4])
        atype = ln.split()[-1]
        el = ELMAP.get(atype, atype if len(atype) <= 2 else atype[0])
        serial += 1
        # PDB atom name field (cols 13-16): e.g. " C1 ", "CL1 "
        tag = f"{el}{serial}"
        if len(el) == 1:
            aname = f" {tag:<3s}"[:4]
        else:
            aname = f"{tag:<4s}"[:4]
        # Strict PDB columns: 17 altLoc blank, 18-20 resname, 22 chain, 23-26 resid, 77-78 element
        line = (
            f"HETATM{serial:5d} {aname} {resname:>3s} {chain}{resid:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {el:>2s}"
        )
        if len(line) < 78:
            line = line.ljust(78)
        lines.append(line)
    return lines

def extract_interactions(inter) -> list[dict]:
    rows = []

    def add(itype: str, obj, extra: dict | None = None):
        site = None
        for attrs in (
            ("restype", "resnr", "reschain"),
            ("restype_l", "resnr_l", "reschain_l"),
        ):
            if all(hasattr(obj, a) for a in attrs):
                # prefer protein side fields without _l
                break
        if hasattr(obj, "restype") and hasattr(obj, "resnr") and hasattr(obj, "reschain"):
            site = f"{obj.restype}:{obj.reschain}:{obj.resnr}"
        row = {"interaction_type": itype, "site": site or ""}
        if extra:
            row.update(extra)
        # distances if present
        for dname in ("distance", "distance_ah", "distance_ad", "distance_ab", "dist"):
            if hasattr(obj, dname):
                try:
                    row["distance"] = round(float(getattr(obj, dname)), 3)
                except Exception:
                    pass
                break
        rows.append(row)

    for b in getattr(inter, "hbonds_ldon", []) or []:
        add("hbond", b, {"role": "ligand_donor"})
    for b in getattr(inter, "hbonds_pdon", []) or []:
        add("hbond", b, {"role": "protein_donor"})
    for b in getattr(inter, "hydrophobic_contacts", []) or []:
        add("hydrophobic", b)
    for b in getattr(inter, "pistacking", []) or []:
        add("pi_stacking", b)
    for b in getattr(inter, "pication_laro", []) or []:
        add("pi_cation", b, {"role": "ligand_aromatic"})
    for b in getattr(inter, "pication_paro", []) or []:
        add("pi_cation", b, {"role": "protein_aromatic"})
    for b in getattr(inter, "saltbridge_lneg", []) or []:
        add("salt_bridge", b, {"role": "ligand_negative"})
    for b in getattr(inter, "saltbridge_pneg", []) or []:
        add("salt_bridge", b, {"role": "protein_negative"})
    for b in getattr(inter, "halogen_bonds", []) or []:
        add("halogen_bond", b)
    for b in getattr(inter, "water_bridges", []) or []:
        add("water_bridge", b)
    for b in getattr(inter, "metal_complexes", []) or []:
        add("metal_complex", b)
    return rows
