#!/usr/bin/env python3
"""Exclude mutation-site contacts, retain the full survivor pool, and prepare top-K for ranking."""
from common import arguments, path, relative_path, work, read_csv, write_csv, write_json, mutation_audit


def filter_candidates(cfg):
    hits = read_csv(work(cfg,'docking_hits.csv'))
    audit = mutation_audit([r['mol_id'] for r in hits],read_csv(work(cfg,'plip_summary.csv')),
                           read_csv(work(cfg,'plip_interactions.csv')),cfg['targets'],cfg['plip']['mutation_sites'])
    passing = {r['mol_id'] for r in audit if r['pass_mutation_filter']}
    survivors = [r for r in hits if r['mol_id'] in passing]
    for row in survivors:
        scores = [float(row[f'vina_{t}']) for t in cfg['targets']]
        row['vina_mean'],row['vina_worst'] = sum(scores)/len(scores),max(scores)
    survivors.sort(key=lambda r:(r['vina_mean'],r['vina_worst'],-float(r['psichic_score']),r['mol_id']))
    for rank,row in enumerate(survivors,1):
        row['pre_rank'] = rank
    fields = ['pre_rank']+(list(hits[0]) if hits else ['mol_id','smiles'])+['vina_mean','vina_worst']
    out = path(cfg['results_dir'])
    write_csv(out/'mutation_free_candidates.csv',survivors,fields)
    write_csv(out/'mutation_filter_audit.csv',audit,
              ['mol_id','plip_complete','mutation_contacts','pass_mutation_filter'])
    shortlist = [dict(r) for r in survivors[:cfg['shortlist']['top_k']]]
    from dock_vina import export_pose
    for row in shortlist:
        for tid in cfg['targets']:
            try:
                pose = path(row[f'pose_{tid}'])
                sdf = pose.with_suffix('.sdf')
                export_pose(pose, sdf)
                row[f'sdf_{tid}'] = relative_path(sdf)
                row[f'pose_conversion_error_{tid}'] = ''
            except Exception as error:
                # Conversion failures are retained for a transparent incomplete final ranking.
                row[f'sdf_{tid}'] = ''
                row[f'pose_conversion_error_{tid}'] = str(error)
    fields += [f'{name}_{t}' for t in cfg['targets'] for name in ['sdf','pose_conversion_error']]
    write_csv(work(cfg,'top_candidates.csv'),shortlist,fields)
    write_json(out/'selection_summary.json',{'docking_hits':len(hits),'mutation_free_pool':len(survivors),
               'top_k':cfg['shortlist']['top_k'],'shortlisted':len(shortlist),
               'pre_ranking':'Vina mean ascending, Vina worst ascending, PSICHIC consensus descending'})
    print(f'Mutation-free pool: {len(survivors)}; shortlisted for PBCNet ranking: {len(shortlist)}')


if __name__ == '__main__':
    filter_candidates(arguments(__doc__))
