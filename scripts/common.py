"""Shared configuration, paths, table helpers, and screening rules."""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def path(value):
    p = Path(value).expanduser()
    return p if p.is_absolute() else ROOT / p


def relative_path(value: os.PathLike[str] | str) -> str:
    """Store paths relative to the project root, independent of the caller's cwd."""
    return os.path.relpath(path(value), ROOT)


def load_config(filename):
    cfg = json.loads(path(filename).read_text())
    if not cfg.get('targets'):
        raise ValueError('Configure at least one target/conformation')
    for name in cfg['targets']:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name):
            raise ValueError(f'Invalid target identifier: {name}')
    if cfg['selection']['aggregate'] not in {'min', 'mean'} or cfg['pbcnet']['aggregate'] not in {'min', 'mean'}:
        raise ValueError('Score aggregation must be min or mean')
    threshold = cfg['selection']['score_threshold']
    if threshold is not None and not math.isfinite(float(threshold)):
        raise ValueError('score_threshold must be finite or null')
    if cfg['shortlist']['top_k'] < 1:
        raise ValueError('shortlist.top_k must be positive')
    for group, keys in [('library', ['chunk_size']), ('psichic', ['batch_size', 'chunk_size']),
                        ('pbcnet', ['batch_size']), ('vina', ['workers', 'cpu_per_job']), ('plip', ['workers'])]:
        if any(cfg[group][key] < 1 for key in keys):
            raise ValueError(f'{group} batch sizes and worker counts must be positive')
    return cfg


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--config', default='config/pipeline.json')
    return load_config(parser.parse_args().config)


def work(cfg, *parts):
    p = path(cfg['work_dir']).joinpath(*parts)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def read_csv(filename):
    with open(filename, newline='', encoding='utf-8-sig') as f:
        return [{k.strip(): (v or '').strip() for k, v in row.items() if k is not None}
                for row in csv.DictReader(f, skipinitialspace=True)]


def write_csv(filename, rows, fields):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    temp = filename.with_suffix(filename.suffix + '.tmp')
    with temp.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(fields)), extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(filename)


def write_json(filename, data):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    filename.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + '\n')


def all_targets_pass(rows, targets, score_column, cutoff):
    """A Vina hit requires exactly one successful, finite result per conformation."""
    from collections import defaultdict
    grouped = defaultdict(list)
    for row in rows:
        grouped[row['mol_id']].append(row)
    result = {}
    for mid, group in grouped.items():
        if len(group) != len(targets) or {r['target'] for r in group} != set(targets):
            continue
        try:
            scores = {r['target']: float(r[score_column]) for r in group}
        except (ValueError, KeyError, TypeError):
            continue
        if all(r.get('status') == 'ok' for r in group) and all(math.isfinite(v) and v < cutoff for v in scores.values()):
            result[mid] = scores
    return result


def mutation_audit(candidate_ids, summaries, interactions, targets, sites):
    from collections import defaultdict
    by_id, contacts = defaultdict(list), defaultdict(set)
    for row in summaries:
        by_id[row['mol_id']].append(row)
    for row in interactions:
        if row['target'] in targets and row['site'] in sites:
            contacts[row['mol_id']].add(row['site'])
    rows = []
    for mid in candidate_ids:
        records = by_id[mid]
        complete = (len(records) == len(targets) and {r['target'] for r in records} == set(targets)
                    and all(r['status'] == 'ok' for r in records))
        hits = sorted(contacts[mid])
        rows.append({'mol_id': mid, 'plip_complete': complete,
                     'mutation_contacts': ';'.join(hits), 'pass_mutation_filter': complete and not hits})
    return rows
