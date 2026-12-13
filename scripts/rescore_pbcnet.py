#!/usr/bin/env python3
"""Rank every shortlisted molecule by predicted relative affinity; never apply a PBCNet cutoff."""
import math
import pickle
import sys
from common import ROOT, arguments, path, work, read_csv, write_csv, write_json


def rank_candidates(candidates, predictions, targets, aggregate):
    grouped = {}
    for row in predictions:
        key = (row['mol_id'],row['target'])
        if key in grouped:
            raise ValueError('Duplicate PBCNet result for a molecule/conformation')
        grouped[key] = row
    ranked = []
    for candidate in candidates:
        row, values, errors = dict(candidate),[],[]
        for tid in targets:
            record = grouped.get((row['mol_id'],tid),{})
            value = record.get('pbcnet_score')
            try:
                value = float(value)
                valid = record.get('status')=='ok' and math.isfinite(value)
            except (TypeError,ValueError):
                valid = False
            row[f'pbcnet_{tid}'] = value if valid else ''
            if valid:
                values.append(value)
            else:
                errors.append(tid+': '+record.get('error','missing or nonfinite score'))
        complete = len(values)==len(targets)
        row['pbcnet_score'] = (sum(values)/len(values) if aggregate=='mean' else min(values)) if complete else ''
        row['pbcnet_status'] = 'ok' if complete else 'incomplete'
        row['pbcnet_error'] = '; '.join(errors)
        ranked.append(row)
    ranked.sort(key=lambda r:(r['pbcnet_status']!='ok',
                              -r['pbcnet_score'] if r['pbcnet_status']=='ok' else 0,int(r['pre_rank'])))
    for rank,row in enumerate(ranked,1):
        row['rank'] = rank
    return ranked


def main():
    cfg = arguments(__doc__)
    candidates = read_csv(work(cfg,'top_candidates.csv'))
    results = []
    if candidates:
        sys.path.insert(0,str(ROOT/'vendor/PBCNet2.0'))
        import dgl
        import numpy as np
        import torch
        from Graph2pickle import graph_save
        device = torch.device(cfg['pbcnet']['device'])
        if device.type=='cuda':
            torch.cuda.set_device(device)
        model = torch.load(path(cfg['pbcnet']['weights']),map_location='cpu',weights_only=False).to(device).eval()
        for tid,target in cfg['targets'].items():
            try:
                reference = work(cfg,'pbcnet',tid,'reference.pkl')
                if not path(target['reference']).is_file() or not path(target['pocket']).is_file():
                    raise FileNotFoundError('Missing reference SDF or receptor pocket')
                graph_save(str(path(target['reference'])),str(path(target['pocket'])),str(reference))
                with reference.open('rb') as f:
                    ref_graph = pickle.load(f)
            except Exception as error:
                results += [{'mol_id':r['mol_id'],'target':tid,'status':'fail','error':'Reference: '+str(error)} for r in candidates]
                continue
            prepared = []
            for row in candidates:
                graph = work(cfg,'pbcnet',tid,row['mol_id']+'.pkl')
                try:
                    if not row.get(f'sdf_{tid}'):
                        raise ValueError(row.get(f'pose_conversion_error_{tid}') or 'Missing mapped pose SDF')
                    sdf = path(row[f'sdf_{tid}'])
                    if not sdf.is_file():
                        raise FileNotFoundError('Mapped pose SDF does not exist')
                    graph_save(str(sdf),str(path(target['pocket'])),str(graph))
                    if not graph.exists():
                        raise ValueError('Graph builder did not create an output')
                    prepared.append((row['mol_id'],graph))
                except Exception as error:
                    results.append({'mol_id':row['mol_id'],'target':tid,'status':'fail','error':str(error)})
            size = cfg['pbcnet']['batch_size']
            with torch.no_grad():
                for start in range(0,len(prepared),size):
                    batch = prepared[start:start+size]
                    try:
                        graphs = []
                        for _,graph in batch:
                            with graph.open('rb') as f:
                                graphs.append(pickle.load(f))
                        delta,_ = model(dgl.batch([ref_graph for _ in batch]).to(device),dgl.batch(graphs).to(device),False)
                        values = delta.detach().cpu().numpy().reshape(-1)
                        if len(values)!=len(batch):
                            raise ValueError('Wrong PBCNet prediction count')
                        for (mid,_),value in zip(batch,values):
                            good = bool(np.isfinite(value))
                            results.append({'mol_id':mid,'target':tid,'status':'ok' if good else 'fail',
                                            'delta_ref_minus_query':float(value) if good else '',
                                            'pbcnet_score':-float(value) if good else '',
                                            'error':'' if good else 'Nonfinite prediction'})
                    except Exception as error:
                        results += [{'mol_id':mid,'target':tid,'status':'fail','error':str(error)} for mid,_ in batch]
    write_csv(work(cfg,'pbcnet_results.csv'),results,
              ['mol_id','target','status','delta_ref_minus_query','pbcnet_score','error'])
    ranked = rank_candidates(candidates,results,cfg['targets'],cfg['pbcnet']['aggregate'])
    fields = ['rank']+(list(candidates[0]) if candidates else ['pre_rank','mol_id','smiles'])
    fields += [f'pbcnet_{t}' for t in cfg['targets']]+['pbcnet_score','pbcnet_status','pbcnet_error']
    out = path(cfg['results_dir'])
    write_csv(out/'final_ranked.csv',ranked,fields)
    write_json(out/'ranking_summary.json',{'shortlisted':len(candidates),'ranked_rows':len(ranked),
               'complete_scores':sum(r['pbcnet_status']=='ok' for r in ranked),'aggregate':cfg['pbcnet']['aggregate'],
               'ranking':'Predicted relative affinity descending; incomplete results last; no score cutoff'})
    print(f'PBCNet ranking complete: {len(ranked)} molecules retained')


if __name__ == '__main__':
    main()
