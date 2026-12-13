#!/usr/bin/env python3
"""Run the screening workflow; pause after the histogram for threshold selection."""
import argparse
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'scripts'))
from common import load_config, relative_path

STAGES = {
    'download': (None, 'download_library.py'),
    'prepare': ('chem', 'prepare_library.py'),
    'psichic': ('psichic', 'screen_psichic.py'),
    'analyze': ('chem', 'analyze_scores.py'),
    'select': ('chem', 'select_hits.py'),
    'dock': ('chem', 'dock_vina.py'),
    'plip': ('chem', 'analyze_plip.py'),
    'filter': ('chem', 'finalize.py'),
    'pbcnet': ('pbcnet', 'rescore_pbcnet.py'),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', nargs='?', default='all', choices=['all', *STAGES])
    parser.add_argument('--config', default='config/pipeline.json')
    parser.add_argument('--from-stage', choices=list(STAGES), default='prepare')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--current-env', action='store_true')
    args = parser.parse_args()
    config = relative_path(args.config)
    cfg = load_config(config)
    stages = list(STAGES)
    stages = stages[stages.index(args.from_stage):] if args.stage == 'all' else [args.stage]
    for stage in stages:
        if stage == 'select' and cfg['selection']['score_threshold'] is None and not args.dry_run:
            print(f'Threshold review: inspect {relative_path(cfg["results_dir"])}/psichic_distribution.png and score_summary.json.\n'
                  f'Set selection.score_threshold, then resume: bash run.sh all --from-stage select --config {config}')
            return
        env, script = STAGES[stage]
        command = ([sys.executable] if args.current_env or env is None else
                   ['conda', 'run', '--no-capture-output', '-n', cfg['environments'][env], 'python'])
        command += [f'scripts/{script}', '--config', str(config)]
        print(f'[{stage}] {shlex.join(["python", *command[1:]] if command[0] == sys.executable else command)}', flush=True)
        if not args.dry_run:
            subprocess.run(command, check=True, cwd=ROOT)


if __name__ == '__main__':
    main()
