#!/usr/bin/env python3
"""SMILES QC, largest-fragment standardization, and disk-backed global deduplication."""
import csv
import hashlib
import math
import re
import sqlite3
from collections import Counter
from pathlib import Path
from common import arguments, path, work, write_json


def library_rows(filename, chunksize):
    import pandas as pd
    with open(filename, 'rb') as source:
        excel = source.read(2) == b'PK'
    if excel or filename.suffix.lower() in {'.xlsx', '.xlsm'}:
        from openpyxl import load_workbook
        with open(filename, 'rb') as source:
            book = load_workbook(source, read_only=True, data_only=True)
            try:
                rows = book.active.iter_rows(values_only=True)
                header = [str(x).strip() for x in next(rows)]
                for values in rows:
                    yield dict(zip(header, values))
            finally:
                book.close()
    else:
        for chunk in pd.read_csv(filename, chunksize=chunksize, dtype=str,
                                 encoding='utf-8', encoding_errors='replace', on_bad_lines='error'):
            yield from chunk.to_dict('records')


def normalize(smiles, qc):
    from rdkit import Chem
    if smiles is None or (isinstance(smiles, float) and math.isnan(smiles)):
        raise ValueError('missing_smiles')
    s = str(smiles).strip()
    if not s or s.lower() in {'nan', 'none'}:
        raise ValueError('missing_smiles')
    for sep in ['jcExt:', 'JCExt:', '|']:
        s = s.split(sep, 1)[0]
    mol = Chem.MolFromSmiles(s.rstrip('.'), sanitize=True)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError('smiles_parse_or_sanitization_failed')
    if qc['largest_fragment']:
        mol = max(Chem.GetMolFrags(mol, asMols=True), key=lambda x:x.GetNumHeavyAtoms())
    size = mol.GetNumHeavyAtoms()
    if size < qc['min_heavy_atoms'] or (qc['max_heavy_atoms'] is not None and size > qc['max_heavy_atoms']):
        raise ValueError('heavy_atom_count_outside_configured_range')
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def prepare(cfg):
    options = cfg['library']
    files = sorted({f for pattern in options['patterns'] for f in path(options['input_dir']).glob(pattern)
                    if f.is_file() and f.suffix.lower() in {'.csv','.xlsx','.xlsm'}})
    if not files:
        raise FileNotFoundError('No library tables matched input_dir/patterns; run download or update the configuration')
    dest = work(cfg, 'library.sqlite')
    if dest.exists():
        raise FileExistsError('QC library already exists; use a fresh work_dir')
    temporary = dest.with_suffix('.tmp.sqlite')
    temporary.unlink(missing_ok=True)
    db = sqlite3.connect(temporary)
    db.execute('CREATE TABLE compounds(mol_id TEXT PRIMARY KEY, smiles TEXT UNIQUE NOT NULL, source_id TEXT, source_file TEXT, source_row INTEGER)')
    counts = Counter(input_rows=0, unique_molecules=0, duplicates=0, qc_rejected=0)
    reasons = Counter()
    limit = options['limit']
    rejected_file = work(cfg, 'qc_rejected.csv')
    try:
        with rejected_file.open('w',newline='',encoding='utf-8') as rejected:
            writer = csv.DictWriter(rejected, fieldnames=['source_file','source_row','source_id','smiles','reason'])
            writer.writeheader()
            for filename in files:
                for index, row in enumerate(library_rows(filename, options['chunk_size']), 2):
                    if limit is not None and counts['input_rows'] >= limit:
                        break
                    lower = {str(k).strip().lower():v for k,v in row.items()}
                    key = next((k for k in ['smiles','smile','smi'] if k in lower), None)
                    if key is None:
                        raise ValueError(f'No SMILES column in {filename.name}')
                    source_id = next((lower[k] for k in ['mol_id','hitid','tsid','id','name'] if k in lower), '')
                    counts['input_rows'] += 1
                    try:
                        smi = normalize(lower[key], options['qc'])
                        mid = str(source_id).strip()
                        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',mid) or mid.lower() in {'nan','none'}:
                            mid = 'M'+hashlib.sha256(smi.encode()).hexdigest()[:24]
                        previous = db.execute('SELECT smiles FROM compounds WHERE mol_id=?',(mid,)).fetchone()
                        if previous and previous[0] != smi:
                            raise ValueError('duplicate_id_with_different_structure')
                        inserted = db.execute('INSERT OR IGNORE INTO compounds VALUES(?,?,?,?,?)',
                                              (mid,smi,str(source_id),filename.name,index)).rowcount
                        counts['unique_molecules' if inserted else 'duplicates'] += 1
                    except (ValueError,RuntimeError) as error:
                        reason = str(error)
                        counts['qc_rejected'] += 1
                        reasons[reason] += 1
                        writer.writerow({'source_file':filename.name,'source_row':index,'source_id':source_id,
                                         'smiles':lower[key],'reason':reason})
                    if counts['input_rows'] % 100000 == 0:
                        db.commit()
                        print(dict(counts),flush=True)
                if limit is not None and counts['input_rows'] >= limit:
                    break
            db.commit()
    finally:
        db.close()
    temporary.replace(dest)
    summary = {**counts,'rejection_reasons':dict(reasons),
               'model_input':'library.sqlite / compounds(mol_id, smiles)',
               'standardization':'RDKit sanitization; configured fragment selection; canonical isomeric SMILES'}
    write_json(work(cfg,'qc_summary.json'),summary)
    print(summary)


if __name__ == '__main__':
    prepare(arguments(__doc__))
