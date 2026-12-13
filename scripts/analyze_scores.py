#!/usr/bin/env python3
"""Plot all affinity predictions and consensus scores before choosing a threshold."""
import math
import sqlite3
from contextlib import closing
from typing import NamedTuple, TypedDict

import numpy as np
from common import arguments, path, write_json
from score_store import ScoreConfig, score_database


class Group(NamedTuple):
    name: str
    table: str
    where: str
    params: tuple[str, ...]


class Distribution(TypedDict):
    n: int
    min: float | None
    max: float | None
    quantiles: dict[str, float | None]


def distribution(
    db: sqlite3.Connection, group: Group, edges: np.ndarray
) -> tuple[np.ndarray, Distribution]:
    source = f"FROM {group.table} WHERE {group.where}"
    counts = np.zeros(len(edges) - 1, dtype=np.int64)
    cursor = db.execute(f"SELECT score {source}", group.params)
    while values := cursor.fetchmany(100_000):
        counts += np.histogram([v[0] for v in values], bins=edges)[0]
    n, low, high = db.execute(
        f"SELECT COUNT(*), MIN(score), MAX(score) {source}", group.params
    ).fetchone()
    quantiles = {}
    for q in (0.5, 0.9, 0.95, 0.99, 0.999):
        offset = int(q * (n - 1))
        quantiles[str(q)] = (
            db.execute(
                f"SELECT score {source} ORDER BY score LIMIT 1 OFFSET ?", (*group.params, offset)
            ).fetchone()[0]
            if n
            else None
        )
    return counts, {"n": n, "min": low, "max": high, "quantiles": quantiles}


def analyze(cfg: ScoreConfig) -> None:
    with closing(score_database(cfg, build=True)) as db:
        plot_scores(db, cfg)


def plot_scores(db: sqlite3.Connection, cfg: ScoreConfig) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42, "font.size": 9})
    groups = [Group(tid, "scores", "target=?", (tid,)) for tid in cfg["targets"]]
    groups.append(
        Group("Consensus (" + cfg["selection"]["aggregate"] + ")", "consensus", "1=1", ())
    )
    low, high = db.execute("SELECT MIN(score),MAX(score) FROM scores").fetchone()
    out = path(cfg["results_dir"])
    out.mkdir(parents=True, exist_ok=True)
    if low == high:
        low, high = low - 0.5, high + 0.5
    edges = np.linspace(low, high, cfg["selection"]["histogram_bins"] + 1)
    cols = min(3, len(groups))
    fig, axes = plt.subplots(
        math.ceil(len(groups) / cols),
        cols,
        figsize=(4 * cols, 3.25 * math.ceil(len(groups) / cols)),
        squeeze=False,
    )
    summaries = {}
    try:
        for ax, group in zip(axes.flat, groups):
            counts, stats = distribution(db, group, edges)
            name, n = group.name, stats["n"]
            summaries[name] = stats
            ax.stairs(counts, edges, fill=True, color="#247A81", alpha=0.8)
            ax.set_title(f"{name} (n = {n:,})")
            ax.set_xlabel("PSICHIC predicted affinity score")
            ax.set_ylabel("Molecule count")
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))
            ax.spines[["top", "right"]].set_visible(False)
        n = db.execute("SELECT COUNT(*) FROM consensus").fetchone()[0]
        count = cfg["selection"]["suggested_candidate_count"]
        cutoff = (
            db.execute(
                "SELECT score FROM consensus ORDER BY score DESC LIMIT 1 OFFSET ?",
                (min(count, n) - 1,),
            ).fetchone()[0]
            if n
            else None
        )
        if cutoff is not None:
            ax = axes.flat[len(groups) - 1]
            ax.axvline(
                cutoff,
                color="#BC657A",
                linestyle="--",
                linewidth=1,
                label=f"Suggested ~{count:,}: {cutoff:.3f}",
            )
            ax.legend(fontsize=8)
        for ax in list(axes.flat)[len(groups) :]:
            ax.set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "psichic_distribution.png", dpi=300)
        fig.savefig(out / "psichic_distribution.pdf")
        summary = {
            "distributions": summaries,
            "aggregate": cfg["selection"]["aggregate"],
            "suggested_candidate_count": count,
            "suggested_score_threshold": cutoff,
            "configured_score_threshold": cfg["selection"]["score_threshold"],
            "note": "All predictions are counted. Review the histogram and set score_threshold; ties may retain more molecules than the suggested count.",
        }
        write_json(out / "score_summary.json", summary)
        print(
            f"Histogram saved; suggested threshold for approximately {count:,} candidates: {cutoff}"
        )
    finally:
        plt.close(fig)


if __name__ == "__main__":
    analyze(arguments(__doc__))
