"""Verify Supplementary Data or the corresponding repository files against Table S4."""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
def check(condition, reason):
    if not condition:
        raise ValueError(reason)

def verify(read):
    index = list(csv.DictReader(io.StringIO(read('index.csv').decode('utf-8-sig'))))
    summary = pd.read_csv(root / 'supplementary_tables/Table_S4_Array_omissions.csv').set_index('omitted')
    compact = pd.read_csv(root / 'data/array_omissions.csv.gz', float_precision='round_trip')
    check(len(index) == len(summary) == 12, 'Expected 12 omissions')
    check({i['omitted'] for i in index} == set(summary.index), 'Omitted accessions')
    check(len(compact) == 12 * 26015, 'DFS extract length')
    families = ('DFS', 'NFS', 'pooled', 'DFS_vs_NFS')
    for item in index:
        gsm = item['omitted']
        row = summary.loc[gsm]
        check(item['file'] == gsm + '.csv' and item['group'] == row['group'], gsm)
        csv_bytes = read(item['file'])
        check(hashlib.sha256(csv_bytes).hexdigest() == item['sha256_csv'], 'Digest for ' + gsm)
        table = pd.read_csv(io.BytesIO(csv_bytes), float_precision='round_trip')
        check(len(table) == int(item['rows']) == 104060, 'Row count for ' + gsm)
        check(set(table.contrast) == set(families), 'Contrasts for ' + gsm)
        check(np.isfinite(table[['logFC', 't', 'P.Value', 'adj.P.Val']]).all().all(), 'Finite values')
        compare = compact[compact.omitted == gsm].set_index('ENTREZID')
        check(compare.index.is_unique and len(compare) == 26015, 'DFS identifiers')
        hit = {}
        for name in families:
            part = table[table.contrast == name].set_index('ENTREZID')
            check(part.index.is_unique and set(part.index) == set(compare.index), 'Identifiers')
            for col in ('P.Value', 'adj.P.Val'):
                check(part[col].between(0, 1).all(), 'Probability bounds')
            hit[name] = part['adj.P.Val'] < 0.05
            check(int(hit[name].sum()) == row[name], gsm + ' ' + name)
            if name == 'DFS':
                for col in ('logFC', 'P.Value', 'adj.P.Val'):
                    check(np.allclose(part.loc[compare.index, col], compare[col], rtol=0, atol=1e-9), col)
        only = hit['pooled'] & ~hit['DFS'] & ~hit['NFS']
        check(int(only.sum()) == row['pooled_only'], 'Pooled only for ' + gsm)
    print('12 omissions, 48 contrasts, 1,248,720 rows. All digests and Table S4 counts agree.')

if __name__ == '__main__':
    if len(sys.argv) == 2:
        with zipfile.ZipFile(sys.argv[1]) as z:
            verify(z.read)
    elif len(sys.argv) == 1:
        directory = root / 'data/array_omission_fits'
        def load(name):
            if name == 'index.csv':
                return (directory / name).read_bytes()
            return gzip.decompress((directory / (name + '.gz')).read_bytes())
        verify(load)
    else:
        raise SystemExit('Usage: python code/check_omissions.py [Supplementary_Data.zip]')

