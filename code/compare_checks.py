"""Descriptive checks on archived estimates. The original adjustment families are fixed."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
home=Path(__file__).resolve().parents[1]
data=home/'data'
dest=Path(sys.argv[1])
dest.mkdir(parents=True,exist_ok=False)
s5=pd.read_csv(home/'supplementary_tables/Table_S5.csv.gz',index_col='ENTREZID')
r=pd.read_csv(data/'rna_primary.csv.gz',index_col='ENTREZID')
a=pd.read_csv(data/'array_sensitivity_DFS.tsv.gz',sep='\t',index_col='ENTREZID')
assert a.index.is_unique and r.index.is_unique and s5.index.is_unique
a=a.loc[s5.index]
x=s5.gse80178_logFC
y=s5.gse134431_primary_logFC
z=s5.gse134431_sensitivity_logFC
nonzero=(x!=0)&(y!=0)
agree=x*y>0
cond=s5.gse134431_primary_BH_FDR_lt_0_05 & (y*z>0)
orig=cond&agree&s5.gse80178_BH_FDR_lt_0_05
assert orig.equals(s5.meets_numerical_criteria)
alt=cond&(a.logFC*y>0)&(a['adj.P.Val']<.05)
assert (x[orig]*a.logFC[orig]>0).all()
assert (a.loc[orig&~alt,'adj.P.Val']>=.05).all()
v=r.loc[s5.index,'AveExpr']
lo=(r.AveExpr>0)&(r.AveExpr<=.1)
zero=r.AveExpr==0
assert (r.loc[zero,'P.Value']==1).all()
checks=[('All RNA genes',len(r)),('RNA mean = 0',zero.sum()),('RNA mean in (0, 0.1]',lo.sum()),('Of these, RNA BH below 0.05',(lo&r.BH_FDR_lt_0_05).sum()),('Of those significant, lower in ulcers',(lo&r.BH_FDR_lt_0_05&(r.logFC<0)).sum()),('From (0, 0.1] in original agreement set',((v>0)&(v<=.1)&orig).sum())]
for desc,mask in [('<= 1',v<=1),('> 1',v>1)]:
 checks.extend([('Nonzero pairs with mean RNA '+desc,(mask&nonzero).sum()),('Same sign among these pairs with mean RNA '+desc,(mask&agree).sum())])
checks.extend([('Original agreement set',orig.sum()),('Array exclusion set',alt.sum()),('Retained after array exclusion',(orig&alt).sum()),('Lost after array exclusion',(orig&~alt).sum()),('Gained after array exclusion',(~orig&alt).sum()),('Opposite array sign in original agreement set',((x*a.logFC<0)&orig).sum())])
tab=pd.DataFrame(checks,columns=['Post hoc comparison','Genes'])
print(tab.to_string(index=False))
tab.to_csv(dest/'Table_S5_Additional_checks.csv',index=False)
out=pd.DataFrame({'mean_RNA_log2_RPKM_plus_one':v,'array_logFC_without_GSM2114233':a.logFC,'array_BH_without_GSM2114233':a['adj.P.Val'],'original_agreement':orig,'agreement_without_GSM2114233':alt},index=s5.index)
out.to_csv(dest/'array_exclusion_comparison.csv.gz')

