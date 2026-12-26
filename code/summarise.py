"""Summarise additional fits. Example: python code/summarise.py ARRAY_DIR RNA_DIR NEW_DIR"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
a,r,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=False)
data=root/'data'
def load(f,sep=','):
    b=pd.read_csv(f,sep=sep,float_precision='round_trip')
    if 'contrast' in b:b=b[b.contrast.eq('DFS')]
    b=b.set_index('ENTREZID')
    assert b.index.is_unique
    p=b['P.Value'].sort_values()
    q=(p*len(p)/np.arange(1,len(p)+1)).iloc[::-1].cummin().clip(upper=1)
    assert np.isfinite(p).all() and (q-b['adj.P.Val']).abs().max()<1e-10
    return b
array=load(data/'array_primary_DFS.tsv.gz','\t')
rna=load(data/'rna_primary.csv.gz')
pair=load(data/'rna_overlap31_sensitivity.csv.gz')
flt=pd.read_csv(r/'rna_filter.csv.gz').set_index('ENTREZID')
assert (flt.eligible==(flt.samples_RPKM_ge_1>=3)).all()
assert (rna.AveExpr-flt.mean21).abs().max()<1e-7
rows=[]; strata=[]; members={}
def summarise(name,x,y,z):
    assert set(y.index)==set(z.index)
    common=x.index.intersection(y.index)
    df=pd.DataFrame({'a':x.logFC,'r':y.logFC,'p':z.logFC,'qA':x['adj.P.Val'],'qR':y['adj.P.Val'],'qP':z['adj.P.Val'],'mean21':flt.mean21}).loc[common]
    assert df.notna().all().all()
    m=df.qA.lt(.05)&df.qR.lt(.05)
    ok=m&(df.a*df.r>0)&(df.r*df.p>0)
    members[name]=set(df.index[ok])
    b=members['Original']
    d=members[name]
    header=dict(setting=name,array_tested=len(x),RNA_tested=len(y),RNA_pass=int((y['adj.P.Val']<.05).sum()),RNA_pair_pass=int((z['adj.P.Val']<.05).sum()))
    for label,where in [('All',df.mean21>=0),('Zero',df.mean21==0),('(0, 0.1]',(df.mean21>0)&(df.mean21<=.1)),('(0.1, 1]',(df.mean21>.1)&(df.mean21<=1)),('>1',df.mean21>1)]:
        s=df[m&where]
        counts=dict(shared=int(where.sum()),both=len(s),up_up=int(((s.a>0)&(s.r>0)).sum()),down_down=int(((s.a<0)&(s.r<0)).sum()),up_down=int(((s.a>0)&(s.r<0)).sum()),down_up=int(((s.a<0)&(s.r>0)).sum()))
        assert sum(list(counts.values())[2:])==len(s)
        counts.update(same_sign=counts['up_up']+counts['down_down'],agreement=int((ok&where).sum()),also_pair_pass=int((ok&where&(df.qP<.05)).sum()))
        if label=='All':
            rows.append(dict(**header,**counts,retained=len(b&d),left=len(b-d),entered=len(d-b),ineligible=int(len(b-set(common)))))
        else:
            strata.append(dict(setting=name,mean21=label,**counts))
summarise('Original',array,rna,pair)
for setting in ['filtered','trend']:
    alt=load(r/f'rna_{setting}_primary.csv.gz')
    assert set(alt.index)==set(flt[flt.eligible].index)
    summarise(setting,array,alt,load(r/f'rna_{setting}_overlap31_sensitivity.csv.gz'))
omissions=pd.read_csv(a/'array_counts.csv').sort_values('omitted')
assert len(omissions)==omissions.omitted.nunique()==12
for row in omissions.itertuples():
    alt=load(a/(row.omitted+'.csv.gz'))
    assert (alt['adj.P.Val']<.05).sum()==row.DFS and len(alt)==26015
    summarise(row.omitted,alt,rna,pair)
frame=pd.DataFrame(rows)
print(frame.to_string(index=False))
print(pd.DataFrame(strata[:12]).to_string(index=False))
frame.to_csv(out/'Table_S5_Sensitivity.csv',index=False)
pd.DataFrame(strata).to_csv(out/'Table_S5_Directions.csv',index=False)
omissions.to_csv(out/'Table_S4_Array_omissions.csv',index=False)
bygene=pd.DataFrame(index=array.index.intersection(rna.index).sort_values())
bygene['eligible_RNA']=flt.eligible
for name,ids in members.items():
    bygene[name]=bygene.index.isin(ids)
assert set(bygene[bygene.Original].index)==members['Original']
bygene.to_csv(out/'sensitivity_membership.csv.gz')
for level in ['feature','gene']:
    x,y=[pd.read_csv(a/(g+'_'+level+'.csv.gz')) for g in ['GSE68183','GSE80178']]
    assert x.equals(y) and x.identifier.is_unique and sorted(x.rank_abs_t)==list(range(1,len(x)+1))
    print(level,'same input processed separately',len(x),'identical rows')

