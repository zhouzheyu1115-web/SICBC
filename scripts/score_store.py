"""Build a consistent score snapshot from the current prediction chunks."""
import csv
import math
import sqlite3
from pathlib import Path
from typing import Collection, Iterator, NamedTuple, TypedDict

from common import work


class Selection(TypedDict):
    aggregate: str
    score_threshold: float | None
    histogram_bins: int
    suggested_candidate_count: int


class ScoreConfig(TypedDict):
    work_dir: str
    results_dir: str
    targets: dict[str, dict]
    selection: Selection


class Prediction(NamedTuple):
    mol_id: str
    target: str
    score: float


def predictions(files: list[Path], targets: Collection[str]) -> Iterator[Prediction]:
    for filename in files:
        with filename.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream)
            for row in reader:
                item = Prediction(row["mol_id"], row["target_id"], float(row["psichic_score"]))
                if not item.mol_id or item.target not in targets or not math.isfinite(item.score):
                    raise ValueError(f"{filename}:{reader.line_num}: invalid prediction {item}")
                yield item


def rebuild(db: sqlite3.Connection, cfg: ScoreConfig) -> None:
    files = sorted(work(cfg, "psichic").glob("screening_chunk_*.csv"))
    if not files:
        raise FileNotFoundError("No PSICHIC prediction chunks were found")
    aggregate = {"min": "MIN", "mean": "AVG"}[cfg["selection"]["aggregate"]]
    targets = cfg["targets"]
    # Include schema changes in the transaction so a failed import preserves the last snapshot.
    with db:
        db.execute("BEGIN IMMEDIATE")
        db.execute("DROP TABLE IF EXISTS consensus")
        db.execute("DROP TABLE IF EXISTS scores")
        db.execute(
            "CREATE TABLE scores(mol_id TEXT, target TEXT, score REAL, PRIMARY KEY(mol_id,target))"
        )
        db.executemany("INSERT INTO scores VALUES(?,?,?)", predictions(files, targets))
        if db.execute("SELECT 1 FROM scores LIMIT 1").fetchone() is None:
            raise ValueError("No valid predictions to analyze")
        db.execute("CREATE INDEX target_scores ON scores(target,score)")
        db.execute(
            f"""CREATE TABLE consensus AS
            SELECT mol_id, {aggregate}(score) AS score FROM scores
            GROUP BY mol_id HAVING COUNT(*) = ?""",
            (len(targets),),
        )
        db.execute("CREATE UNIQUE INDEX consensus_ids ON consensus(mol_id)")
        db.execute("CREATE INDEX consensus_scores ON consensus(score DESC,mol_id)")


def score_database(cfg: ScoreConfig, build: bool = False) -> sqlite3.Connection:
    filename = work(cfg, "psichic_scores.sqlite")
    if not build:
        if not filename.is_file():
            raise FileNotFoundError("Run analyze before selecting a score threshold")
        return sqlite3.connect(filename.as_uri() + "?mode=ro", uri=True)

    fresh = not filename.exists()
    db = sqlite3.connect(filename)
    try:
        rebuild(db, cfg)
    except Exception:
        db.close()
        if fresh:
            filename.unlink()
        raise
    return db
