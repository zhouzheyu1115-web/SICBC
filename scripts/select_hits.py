#!/usr/bin/env python3
"""Apply a user-selected PSICHIC consensus-affinity threshold."""
import sqlite3
from contextlib import closing
from typing import Iterator

from common import arguments, work, write_csv, write_json
from score_store import ScoreConfig, score_database

Hit = dict[str, str | float]


def selected_rows(db: sqlite3.Connection, threshold: float, targets: list[str]) -> Iterator[Hit]:
    query = """
        SELECT c.mol_id, c.score, l.smiles
        FROM consensus AS c LEFT JOIN library.compounds AS l ON l.mol_id = c.mol_id
        WHERE c.score >= ?
        ORDER BY c.score DESC, c.mol_id
    """
    for mid, score, smiles in db.execute(query, (threshold,)):
        if smiles is None:
            raise ValueError(f"Prediction ID is not present in the QC library: {mid}")
        scores = dict(db.execute("SELECT target,score FROM scores WHERE mol_id=?", (mid,)))
        yield {
            "mol_id": mid,
            "smiles": smiles,
            "psichic_score": score,
            "psichic_worst": min(scores.values()),
            **{f"PSI_{target}": scores[target] for target in targets},
        }


def select(cfg: ScoreConfig) -> None:
    threshold = cfg["selection"]["score_threshold"]
    if threshold is None:
        print("Review the affinity histogram, set selection.score_threshold, and rerun select.")
        return
    targets = list(cfg["targets"])
    fields = ["mol_id", "smiles", "psichic_score", "psichic_worst", *[f"PSI_{t}" for t in targets]]
    with closing(score_database(cfg)) as db:
        library = work(cfg, "library.sqlite")
        if not library.is_file():
            raise FileNotFoundError(library)
        db.execute("ATTACH DATABASE ? AS library", (library.as_uri() + "?mode=ro",))
        total = db.execute("SELECT COUNT(*) FROM consensus").fetchone()[0]
        rows = list(selected_rows(db, threshold, targets))
    write_csv(work(cfg, "primary_hits.csv"), rows, fields)
    write_json(
        work(cfg, "selection_summary.json"),
        {
            "eligible_molecules": total,
            "score_threshold": threshold,
            "selected_molecules": len(rows),
            "aggregate": cfg["selection"]["aggregate"],
        },
    )
    print(f"PSICHIC threshold {threshold}: {len(rows):,}/{total:,} molecules selected")


if __name__ == "__main__":
    select(arguments(__doc__))
