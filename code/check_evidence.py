"""Check published numbers against saved effects. No fitted models are run."""
from pathlib import Path
from collections import Counter
from datetime import datetime
import gzip, hashlib, re, sys, tarfile, json
import numpy as np
import pandas as pd
if not __debug__:
    raise RuntimeError("Use normal Python without optimization")
base = Path(__file__).resolve().parents[1]
d = base / "data"
t = base / "supplementary_tables"
def sheet(name):
    return pd.read_csv(t / ("Table_S" + name + ".csv"))
u = sheet("2_Units")
assert len(u) == 94 and sum(u["Accession rows"]) == 127
assert sum(u["Measurement records after matching"]) == 121
a = pd.read_csv(d / "array_files.csv")
assert len(a) == 18 and a.sha256.nunique() == 12 and a.date_agreement.all()
pairs = sheet("1_Control_pairs")
assert len(pairs) == 6
for _, row in pairs.iterrows():
    for series in ("GSE80178", "GSE68183"):
        r = a.set_index("gsm").loc[row[series + " accession"]]
        assert r.series == series and r.group == row.Group
        assert r.archive_member == row[series + " raw filename"]
        assert r.sha256 == row["SHA-256 of each decompressed file"]
        assert r.bytes_uncompressed == row[series + " decompressed bytes"]
for omit in [None, *a.loc[a.series == "GSE80178", "gsm"]]:
    m = a[a.series == "GSE80178"]
    if omit:
        m = m[m.gsm != omit]
    dates = m.affymetrix_scan_date_UTC.str[:10]
    assert set(dates) == {"2013-03-22", "2013-08-09"}
    flag = dates == "2013-03-22"
    assert flag.equals(m.group == "DFU")
    X = pd.get_dummies(m.group, dtype=float)
    assert np.linalg.matrix_rank(X) == np.linalg.matrix_rank(np.column_stack((X, flag))) == 3
if len(sys.argv) > 1:
    for series in a.series.unique():
        path = Path(sys.argv[1]) / series / (series + "_RAW.tar")
        with tarfile.open(path) as bundle:
            for v in a[a.series == series].itertuples():
                raw = gzip.decompress(bundle.extractfile(v.archive_member).read())
                assert len(raw) == v.bytes_uncompressed and hashlib.sha256(raw).hexdigest() == v.sha256
                hdr = raw[:40000].replace(b"\x00", b"")
                stamp = re.search(rb"affymetrix-scan-date.{0,3}?(20\d\d-\d\d-\d\dT\d\d:\d\d:\d\dZ)", hdr).group(1).decode()
                field = hdr.split(b"affymetrix-partial-dat-header", 1)[1][:360]
                dat = re.search(rb"(\d{2}/\d{2}/\d{2}) \d{2}:\d{2}:\d{2}", field).group(1).decode()
                assert stamp == v.affymetrix_scan_date_UTC and dat == v.DAT_date
                assert datetime.strptime(dat, "%m/%d/%y").date().isoformat() == stamp[:10]
                assert v.platform.encode() in hdr
    print("18 decompressed arrays, scan timestamps and DAT dates verified")
r = pd.read_csv(d / "rna_samples.csv")
assert r.group_code.value_counts().to_dict() == {"DFU":13,"DFS":8}
excl = set(r.gsm_accession[r.overlap31_sensitivity_exclude])
assert excl == {"GSM3946488","GSM3946502"}
assert r.loc[~r.overlap31_sensitivity_exclude, "group_code"].value_counts().to_dict() == {"DFU":12,"DFS":7}
arr = {int(v.title.split()[-1]):v.gsm for v in a[a.group=="DFU"].itertuples()}
rna = {int(re.match(r"UM(\d+)W", v.source_sample_alias)[1]):v.gsm_accession for v in r.itertuples() if v.source_sample_alias.startswith("UM")}
assert len(rna) == 9
matches = {(arr[k],rna[k]) for k in arr.keys() & rna.keys()}
lab = pd.read_csv(d / "label_matches.csv")
assert matches == set(zip(lab.array,lab.rna)) and len(matches) == 5
assert len([y for x,y in matches if y not in excl]) == 4
print("Units, label matches, design rank and joint exclusion verified")
def estimates(name, sep=","):
    x = pd.read_csv(d / name, sep=sep, index_col="ENTREZID")
    assert x.index.is_unique
    assert (x.BH_FDR_lt_0_05 == (x["adj.P.Val"] < .05)).all()
    return x
thresholds = sheet("4_Array_threshold_counts")
for mode, label in (("primary","All 12"),("sensitivity","Excluding GSM2114233")):
    arrays = [estimates("array_"+mode+"_"+k+".tsv.gz", "\t") for k in ("DFS", "NFS", "pooled")]
    if mode == "primary":
        main = arrays[0]
    flags = pd.concat([x.BH_FDR_lt_0_05 for x in arrays],axis=1)
    assert len(flags)==26015 and not flags.isna().any().any()
    if mode == "primary":
        dfs, nfs, pooled = (frame.loc[flags.index] for frame in arrays)
        only = ~flags.iloc[:,0] & ~flags.iloc[:,1] & flags.iloc[:,2]
        assert np.allclose(pooled.logFC, (dfs.logFC+nfs.logFC)/2, atol=1e-12, rtol=1e-12)
        ratio = pooled.moderated_SE / dfs.moderated_SE
        assert np.allclose(ratio, np.sqrt(2/3), atol=1e-12, rtol=1e-12)
        assert np.allclose(nfs.moderated_SE, dfs.moderated_SE, atol=1e-12, rtol=1e-12)
        # Post hoc description of already fitted contrasts. No new significance test.
        same = (dfs.logFC*nfs.logFC > 0) & only
        higher = int((same & (dfs.logFC > 0)).sum())
        lower = int((same & (dfs.logFC < 0)).sum())
        assert only.sum() == same.sum() == 2434 and (higher, lower) == (1662,772)
        print("Only pooled threshold met: both separate signs positive", higher, "both negative", lower)
    c = Counter(map(tuple,flags.values))
    expected = {tuple(row[1:4]):row[4] for row in thresholds.values if row[0]==label}
    assert c==Counter(expected),(c,expected)
    counts=json.loads((d/(mode+".json")).read_text())["gene_level_counts"]
    assert flags.sum().tolist()==[counts["DFU_vs_"+k]["bh_fdr_lt_0_05"] for k in ("DFS","NFS","FS_NAIVE")]
    print(label,flags.sum().tolist(),"pooled only",c[(False,False,True)])
p = estimates("rna_primary.csv.gz")
s = estimates("rna_overlap31_sensitivity.csv.gz").loc[p.index]
assert len(p)==len(s)==26107 and p.BH_FDR_lt_0_05.sum()==4976 and s.BH_FDR_lt_0_05.sum()==4995
assert (p.BH_FDR_lt_0_05 & s.BH_FDR_lt_0_05 & (p.logFC*s.logFC>0)).sum()==4465
assert ((p.logFC!=0)&(s.logFC!=0)).sum()==22567 and (p.logFC*s.logFC>0).sum()==21124
assert [round(p.logFC.corr(s.logFC,method=k),3) for k in ("pearson","spearman")] == [.984,.954]
z=pd.read_csv(t/"Table_S5.csv.gz",index_col="ENTREZID")
assert z.index.is_unique and set(z.index)==set(main.index)&set(p.index)
for x, prefix in [(main,"gse80178"),(p,"gse134431_primary"),(s,"gse134431_sensitivity")]:
    for column in ("logFC","moderated_SE","P.Value","adj.P.Val","BH_FDR_lt_0_05"):
        np.testing.assert_allclose(x.loc[z.index,column],z[prefix+"_"+column.replace(".","_")],atol=1e-15,rtol=1e-11,equal_nan=True)
    if prefix.startswith("gse134431"):
        part=x.loc[z.index]
        blank=part[part.moderated_SE.isna()]
        assert (blank.logFC==0).all() and (blank.t==0).all() and (blank["P.Value"]==1).all()
        assert len(blank)==(2206 if prefix.endswith("primary") else 2242)
x,y,v = [table.loc[z.index,"logFC"] for table in (main,p,s)]
both=z.gse80178_BH_FDR_lt_0_05 & z.gse134431_primary_BH_FDR_lt_0_05
same=x*y>0
stable=y*v>0
keep=both&same&stable
sig=z.gse134431_sensitivity_BH_FDR_lt_0_05
assert (same==z.same_nonzero_primary_direction).all()
assert (stable==z.overlap31_sensitivity_direction_stable).all()
assert (keep==z.meets_numerical_criteria).all()
numbers=[len(z),((x!=0)&(y!=0)).sum(),same.sum(),both.sum(),(both&(x*y<0)).sum(),keep.sum(),(keep&(x>0)).sum(),(keep&(x<0)).sum(),(keep&sig).sum(),(keep&~sig).sum()]
assert numbers == sheet("5_Counts").Genes.tolist() == [22318,20112,11182,1860,364,1496,313,1183,1336,160]
values=pd.read_csv(d/"cross_summary.csv").value
np.testing.assert_allclose(values,[*numbers[:3],numbers[2]/numbers[1],x.corr(y),x.corr(y,method="spearman"),z.gse80178_BH_FDR_lt_0_05.sum(),z.gse134431_primary_BH_FDR_lt_0_05.sum(),keep.sum()],rtol=1e-11)
print("Shared genes, directions, both thresholds, sensitivity",list(map(int,numbers)))
libraries=sheet("2_Foot_libraries")
assert len(libraries)==14 and libraries.participant_alias.nunique()==11 and libraries.expected_cells_pre_qc.sum()==45514
profiles=sheet("2_Participant_profiles")
assert len(profiles)==171 and profiles.retained_cells.sum()==39238 and profiles.total_raw_counts.sum()==351620642
eligible=profiles[(profiles.retained_cells>=20)&(profiles.total_raw_counts>=1000)]
assert eligible.index.equals(profiles.index[profiles.eligible_pseudobulk])
de=pd.read_csv(d/"cell_tests.csv.gz")
assert len(de)==65624 and de.cell_type.nunique()==8 and round(de.global_FDR.min(),3)==.309 and (de.global_FDR>=.05).all()
table=sheet("2_Model_eligibility")
minima=pd.read_csv(d/"FigureS1_celltype_global_fdr_summary.csv").set_index("cell_type")
for row in table.itertuples():
    counts=eligible.loc[eligible.cell_type==row.cell_type,"biological_group"].value_counts()
    h,n=counts.get("DFU_HEALER",0),counts.get("DFU_NONHEALER",0)
    assert (h,n)==(row.eligible_healer_participants,row.eligible_nonhealer_participants)
    assert (min(h,n)>=3)==row.model_eligible
    dx=de[de.cell_type==row.cell_type]
    assert len(dx)==row.genes_tested
    if row.model_eligible:
        assert (dx.healer_participants==h).all() and (dx.nonhealer_participants==n).all()
        assert np.isclose(dx.global_FDR.min(),minima.loc[row.cell_type,"minimum_global_FDR"])
ab=pd.read_csv(d/"FigureS1_eligible_participant_abundance.csv")
assert len(ab)==88 and (ab.groupby("cell_type").participant_alias.nunique()==11).all()
assert len(pd.read_csv(d/"umap.csv.gz"))==39238
print("Participant counts, eligible profiles, category tests and minima verified")

for mode in ("primary","sensitivity"):
    other = estimates("array_"+mode+"_DFS_vs_NFS.tsv.gz",sep="\t")
    assert len(other)==26015 and not other.BH_FDR_lt_0_05.any()
signature=sheet("2_Signature")
markers=sheet("2_Markers")
marker_set=set(markers.gene[markers.canonical_label=="HEALING_ASSOCIATED_FIBROBLAST_STATE"])
assert (signature.gene.isin(marker_set)==signature.also_HE_annotation_marker).all()
assert signature.also_HE_annotation_marker.sum()==11 and len(signature)==18
assert set(signature.gene[signature.supporting_workbooks.isna()])=={"IL6","HIF1A","TNFAIP6"}
scores=sheet("2_Descriptive_scores")
assert len(scores)==22 and (scores.meets_cell_and_count_minima==((scores.retained_cells>=20)&(scores.total_raw_counts>=1000))).all()
assert sorted(scores.retained_cells[~scores.meets_cell_and_count_minima])==[3,4,6]
assert len(sheet("3_GEO_fields"))==21
assert sheet("5_Sample_distributions").series.value_counts().to_dict()=={"GSE80178":12,"GSE134431":21}
assert sheet("5_Residual_variance").groupby("series").genes.sum().to_dict()=={"GSE80178":26015,"GSE134431":26107}
assert sheet("5_Additional_checks").Genes.tolist()==[26107,3495,5429,923,912,15,9730,4163,10382,7019,1496,1285,1275,221,10,0]
checks=pd.read_csv(d/"array_exclusion_comparison.csv.gz",index_col="ENTREZID")
assert checks.original_agreement.equals(z.meets_numerical_criteria)
assert checks.agreement_without_GSM2114233.sum()==1285
print("Diagnostics, additional checks, intact skin contrasts, and signature provenance verified")

# Independently reconstruct agreement membership for every distributed fit.
def family(df):
    raw=df["P.Value"].to_numpy()
    ix=np.argsort(raw)
    adj=np.minimum.accumulate((raw[ix]*len(raw)/np.arange(1,len(raw)+1))[::-1])[::-1].clip(max=1)
    assert np.allclose(adj,df["adj.P.Val"].to_numpy()[ix],atol=1e-9,rtol=1e-8)
    assert df.ENTREZID.is_unique
    return df.set_index("ENTREZID")
def loadcsv(name):
    return pd.read_csv(d/(name+".csv.gz"),float_precision="round_trip")
aa=family(pd.read_csv(d/"array_primary_DFS.tsv.gz",sep="\t",float_precision="round_trip"))
ab=loadcsv("array_omissions")
membership=loadcsv("sensitivity_membership").set_index("ENTREZID")
assert membership.index.is_unique and len(membership)==22318
assert membership.Original.sort_index().equals(z.meets_numerical_criteria.sort_index())
sens=sheet("5_Sensitivity").set_index("setting")
directions=sheet("5_Directions")
keep=loadcsv("rna_filter").set_index("ENTREZID")
assert (keep.eligible==(keep.samples_RPKM_ge_1>=3)).all() and keep.eligible.sum()==13083
assert len(sens)==15 and len(ab)==12*26015 and len(directions)==60
for label,row in sens.iterrows():
    array=family(ab.loc[ab.omitted==label]) if label.startswith("GSM") else aa
    pref="rna_"+(label+"_" if label in ("filtered","trend") else "")
    r1=family(loadcsv(pref+"primary"))
    r2=family(loadcsv(pref+"overlap31_sensitivity"))
    assert len(array)==26015 and len(r1)==row.RNA_tested and set(r1.index)==set(r2.index)
    if label in ("filtered","trend"):assert set(r1.index)==set(keep[keep.eligible].index)
    assert (r1["adj.P.Val"]<.05).sum()==row.RNA_pass and (r2["adj.P.Val"]<.05).sum()==row.RNA_pair_pass
    common=array.index.intersection(r1.index)
    assert len(common)==row.shared
    ax,ry,rz=[b.loc[common] for b in [array,r1,r2]]
    joint=ax["adj.P.Val"].lt(.05)&ry["adj.P.Val"].lt(.05)
    index=joint & (ax.logFC*ry.logFC>0)&(ry.logFC*rz.logFC>0)
    assert joint.sum()==row.both and index.sum()==row.agreement
    assert (index & rz["adj.P.Val"].lt(.05)).sum()==row.also_pair_pass
    assert set(common[index])==set(membership.index[membership[label]])
    assert (membership.Original&membership[label]).sum()==row.retained
    assert row.retained+row.entered==row.agreement and row.retained+row.left==1496
    assert len(set(membership.index[membership.Original])-set(common))==row.ineligible
    means=keep.loc[common,"mean21"]
    strata=[means==0,(means>0)&(means<=.1),(means>.1)&(means<=1),means>1]
    for rec,which in [(row,means>=0)]+list(zip(directions[directions.setting==label].itertuples(),strata)):
        hit=joint&which
        assert which.sum()==rec.shared and hit.sum()==rec.both
        assert (index&which).sum()==rec.agreement
        assert (hit&(ax.logFC>0)&(ry.logFC>0)).sum()==rec.up_up
        assert (hit&(ax.logFC<0)&(ry.logFC<0)).sum()==rec.down_down
        assert (hit&(ax.logFC>0)&(ry.logFC<0)).sum()==rec.up_down
        assert (hit&(ax.logFC<0)&(ry.logFC>0)).sum()==rec.down_up
for series in ["GSE80178","GSE68183"]:
    tab=loadcsv(series+"_gene")
    assert len(tab)==26015 and tab.identifier.is_unique
    if series=="GSE80178": control=tab
    else: assert control.equals(tab)
if len(sys.argv)==1:print("Saved tables only. Raw archives were not supplied.")
print("All 15 settings and 60 expression strata reconciled to gene-level results.")

# Agreement across all single-array omissions in the original set.
ids = membership.index[membership.Original]
effects = ab.pivot(index="ENTREZID",columns="omitted",values="logFC").loc[ids]
q = ab.pivot(index="ENTREZID",columns="omitted",values="adj.P.Val").loc[ids]
assert effects.shape == (1496, 12)
stable = effects.mul(aa.logFC.loc[ids],axis=0).gt(0).all(axis=1)
assert stable.all() and q.lt(.05).equals(membership.loc[ids,q.columns])
freq = q.lt(.05).sum(axis=1)
table = sheet("4_Agreement_retention")
assert table.iloc[:,0].tolist() == list(range(13))
assert table.iloc[:,1].tolist() == freq.value_counts().sort_index().tolist()
assert table.iloc[:,2].tolist() == freq[stable].value_counts().sort_index().tolist()
assert int((freq == 12).sum()) == 788
assert sheet("4_Pooled_directions").Genes.tolist() == [1662, 0, 0, 772]
assert sheet("3_RNA_input").iloc[0,3] == json.loads((d/"analysis_parameters.json").read_text())["inputs"]["source_rpkm_workbook"]["sha256"]
print("In all 12 omissions: 1496 signs retained, 788 retained all numerical criteria.")

# Comparison on a common eligible set, retaining the original adjustments in row one.
common_eligible = z.loc[membership.index[membership.eligible_RNA]]
orig_both = common_eligible.gse80178_BH_FDR_lt_0_05 & common_eligible.gse134431_primary_BH_FDR_lt_0_05
orig_concordant = common_eligible.meets_numerical_criteria
assert len(common_eligible) == 12177
fixed = [[int(orig_both.sum()),int(orig_concordant.sum()),int((orig_both & ~orig_concordant).sum())]]
for setting in ["filtered","trend"]:
    row = sens.loc[setting]
    assert row.shared == len(common_eligible) and row.same_sign == row.agreement
    fixed.append([int(row.both),int(row.agreement),int(row.up_down + row.down_up)])
assert sheet("5_Filter_comparison").iloc[:,1:4].values.tolist() == fixed
print("Restricted original results and both refits (both, agreement, opposite):", fixed)

# Feature-level array summaries in the 12-array analysis.
metrics = sheet("4_Array_quality")
assert set(metrics.gsm_accession) == set(a.gsm[a.series == "GSE80178"])
assert metrics.loc[metrics.RLE_IQR>.5,"group_code"].tolist() == ["DFU"]*5
assert np.isclose(metrics.minimum_pairwise_correlation.min(),.71533476557421)
assert metrics.loc[metrics.mean_pairwise_correlation.idxmin(),"gsm_accession"]=="GSM2114232"
assert metrics.loc[metrics.RLE_IQR.idxmax(),"gsm_accession"]=="GSM2114232"
controls = a[(a.series=="GSE80178") & (a.group!="DFU")].sort_values("affymetrix_scan_date_UTC")
assert controls.group.tolist()==["NFS"]*3+["DFS"]*3
if len(sys.argv)>2:
    raw_counts=Path(sys.argv[2])
    expected_files=pd.read_csv(d/"foot_files.csv")
    assert len(expected_files)==14 and expected_files.gsm_accession.is_unique
    for row in expected_files.itertuples():
        path=raw_counts/row.filename
        assert path.stat().st_size==row.compressed_bytes
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row.sha256
    print("14 compressed foot library digests matched.")
print("Scan date rank verified in the full fit and each of the 12 omissions.")
