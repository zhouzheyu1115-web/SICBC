#!/usr/bin/env python3
"""Run the original PSICHIC graph/model implementation with bounded-size chunks."""
import json
import sqlite3
import sys
from common import ROOT, arguments, path, work, write_csv, write_json


def load_model(weights, device):
    import torch
    from models.net import net
    cfg = json.loads((weights/'config.json').read_text())
    deg = torch.load(weights/'degree.pt', map_location=device)
    model = net(deg['ligand_deg'], deg['protein_deg'], **cfg['params'],
                regression_head=cfg['tasks']['regression_task'],
                classification_head=cfg['tasks']['classification_task'],
                multiclassification_head=cfg['tasks']['mclassification_task'], device=device)
    model.load_state_dict(torch.load(weights/'model.pt', map_location=device))
    return model.to(device).eval()


def main():
    cfg = arguments(__doc__)
    sys.path.insert(0, str(ROOT/'vendor/PSICHIC'))
    import numpy as np
    import pandas as pd
    import torch
    from torch_geometric.loader import DataLoader
    from utils.dataset import ProteinMoleculeDataset
    from utils.ligand_init import smiles2graph
    options = cfg['psichic']
    device = torch.device(options['device'])
    if device.type == 'cuda':
        torch.cuda.set_device(device)
    torch.manual_seed(cfg['vina']['seed'])
    from Bio.PDB import PDBParser
    from Bio.SeqUtils import seq1
    targets = {}
    for tid, target in cfg['targets'].items():
        if target.get('sequence'):
            targets[tid] = target['sequence']
        else:
            chain = PDBParser(QUIET=True).get_structure(tid, str(path(target['structure'])))[0][target['chain']]
            targets[tid] = ''.join(seq1(r.resname, custom_map={'MSE':'M'}) for r in chain if r.id[0]==' ')
        if not targets[tid]:
            raise ValueError(f'No protein sequence available for {tid}')
    cache = path(options['protein_cache'])
    protein = torch.load(cache, map_location='cpu') if cache.exists() else {}
    missing = list(dict.fromkeys(s for s in targets.values() if s not in protein))
    if missing:
        from utils.protein_init import protein_init
        protein.update(protein_init(missing))
        torch.save(protein, work(cfg, 'protein_cache.pt'))
    model = load_model(path(options['weights']), device)
    folder = work(cfg, 'psichic', 'placeholder').parent
    if list(folder.glob('screening_chunk_*.csv')):
        raise FileExistsError('PSICHIC output exists; use a new work_dir to avoid stale chunks')
    library = work(cfg, 'library.sqlite')
    if not library.exists():
        raise FileNotFoundError('Run prepare before PSICHIC inference')
    db = sqlite3.connect(library)
    cursor = db.execute('SELECT mol_id, smiles FROM compounds ORDER BY rowid')
    errors, total, chunk_index = [], 0, 0
    while True:
        records = cursor.fetchmany(options['chunk_size'])
        if not records:
            break
        ligand = {}
        valid = []
        for mid, smi in records:
            try:
                graph = smiles2graph(smi)
                if graph['atom_idx'].min() < 0 or graph['atom_idx'].max() >= 20:
                    raise ValueError('atom_type_not_supported_by_model')
                ligand[smi] = graph
                valid.append((mid, smi))
            except Exception as e:
                errors.append({'mol_id': mid, 'error': str(e)})
        if not valid:
            continue
        pairs = pd.DataFrame([{'ID': f'{mid}_{tid}', 'mol_id': mid, 'target_id': tid,
                               'Ligand': smi, 'Protein': sequence}
                              for tid, sequence in targets.items() for mid, smi in valid])
        ds = ProteinMoleculeDataset(pairs, ligand, protein, device=device)
        loader = DataLoader(ds, batch_size=options['batch_size'], shuffle=False,
                            follow_batch=['mol_x', 'clique_x', 'prot_node_aa'])
        predictions = []
        with torch.no_grad():
            for data in loader:
                data = data.to(device)
                output = model(
                    mol_x=data.mol_x, mol_x_feat=data.mol_x_feat, bond_x=data.mol_edge_attr,
                    atom_edge_index=data.mol_edge_index, clique_x=data.clique_x,
                    clique_edge_index=data.clique_edge_index, atom2clique_index=data.atom2clique_index,
                    residue_x=data.prot_node_aa, residue_evo_x=data.prot_node_evo,
                    residue_edge_index=data.prot_edge_index, residue_edge_weight=data.prot_edge_weight,
                    mol_batch=data.mol_x_batch, prot_batch=data.prot_node_aa_batch,
                    clique_batch=data.clique_x_batch, save_cluster=False)
                predictions.extend(output[0].detach().cpu().reshape(-1).tolist())
        if len(predictions) != len(pairs) or not np.isfinite(predictions).all():
            raise RuntimeError('PSICHIC returned missing or nonfinite predictions')
        pairs['psichic_score'] = predictions
        pairs = pairs.rename(columns={'Ligand': 'smiles'})
        filename = folder/f'screening_chunk_{chunk_index:05d}.csv'
        pairs[['mol_id', 'target_id', 'smiles', 'psichic_score']].to_csv(filename, index=False)
        total += len(pairs)
        chunk_index += 1
        print(f'{filename.name}: pairs={len(pairs)}, total={total}', flush=True)
    db.close()
    write_csv(work(cfg, 'psichic', 'failed_ligands.csv'), errors, ['mol_id', 'error'])
    write_json(work(cfg, 'psichic', 'summary.json'), {'pairs': total, 'chunks': chunk_index, 'failed_ligands': len(errors)})


if __name__ == '__main__':
    main()
