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
for omit in (False, True):
    m = a[a.series == "GSE80178"]
    if omit:
        m = m[m.gsm != "GSM2114233"]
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
                dat = re.search(rb"(\d{2}/\d{2}/\d{2}) \d{2}:\d{2}:\d{2}", hdr).group(1).decode()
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



