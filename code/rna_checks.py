"""Check group summaries from the deposited expression workbook. No model fits."""
import sys,hashlib,json
from pathlib import Path
import pandas as pd
import numpy as np
if not __debug__: raise RuntimeError('Run without optimization')
home=Path(__file__).resolve().parents[1]
d=home/'data'
workbook=Path(sys.argv[1])
assert hashlib.sha256(workbook.read_bytes()).hexdigest()==json.loads((d/'analysis_parameters.json').read_text())['inputs']['source_rpkm_workbook']['sha256']
s=pd.read_csv(d/'rna_samples.csv')
f=pd.read_excel(workbook,sheet_name='181016_diabetic_rna-seq_results',header=None,skiprows=4,keep_default_na=False,engine='openpyxl')
assert f.shape==(27974,25)
x=f.iloc[3:].copy()
x.index=x.iloc[:,0].astype(str).str.strip()
x.columns=f.iloc[2].tolist()
gene=pd.read_csv(d/'rna_primary.csv.gz',index_col='ENTREZID',keep_default_na=False)
assert len(gene)==26107 and gene.contributing_source_symbols.is_unique
sel=x[x.index.isin(gene.contributing_source_symbols)]
assert sel.index.is_unique
log=np.log2(1+sel.loc[gene.contributing_source_symbols,list(s.workbook_sample_id)].to_numpy(dtype=float))
assert log.shape==(26107,21) and np.isfinite(log).all()
low=(log.mean(1)>0)&(log.mean(1)<=.1)
assert low.sum()==5429
group=[log[:,s.group_code==g] for g in ('DFU','DFS')]
assert np.max(np.abs(group[0].mean(1)-group[1].mean(1)-gene.logFC.to_numpy())) < 1e-11
summary=[]
for g,mat in zip(('DFU','DFS'),group):
    summary.append([g,mat.shape[1],np.median((mat==0).sum(0)),np.median(np.median(mat,axis=0)),np.median(mat[low].var(axis=1,ddof=1))])
report=pd.DataFrame(summary,columns=['Group','Specimens','Median zero genes per specimen','Median of specimen medians','Median within-group variance for the 5429 genes with mean in (0, 0.1]'])
print(report.to_string(index=False))
if len(sys.argv)>2:
    report.to_csv(sys.argv[2],index=False,mode='x')
else:
    expected=pd.read_csv(home/'supplementary_tables/Table_S5_RNA_distributions.csv')
    pd.testing.assert_frame_equal(report,expected,check_dtype=False,rtol=1e-10,atol=1e-12)
    print('Expression workbook, all gene differences and group summaries verified.')


