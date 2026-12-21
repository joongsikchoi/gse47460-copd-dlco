"""R2.2: robustness of the alveolar-capillary fraction to the deconvolution estimator.
(a) number of markers 10/20/50 and gamma 0.5/0.7/1/1.5; (b) reference-free canonical marker score fixed a priori;
(c) marker lists per platform and their overlap.
Usage: python 17_deconv_robust.py <geo dir> <repo analysis dir> <out dir>"""
import sys, os, gzip, io, json, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
G, A, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
ref = json.load(open(f"{A}/10_deconvolution/gse136831_reference_markers.json")); groups = ref["groups"]
R = pd.DataFrame(ref["mean_cp10k"], index=ref["genes"], columns=groups); R = R[~R.index.duplicated()]
c = pd.read_csv(f"{A}/01_cohort/cohort_qc_177.tsv", sep="\t")
c["Male"] = (c.Sex == "Male").astype(int); c["Current"] = (c.Smoking == "Current").astype(int)
c["sq"] = np.sqrt(c.Emphysema); c["D10"] = c.DLCO / 10
orig = pd.read_csv(f"{A}/10_deconvolution/deconv_proportions_186.csv")
F = "D10+FEV1+sq+Age+Male+Current"
CANON = {"AT1": ["AGER", "RTKN2", "CLIC5", "EMP2", "CAV1", "GPRC5A"],
         "aCap": ["EDNRB", "HPGD", "CA4", "APLN", "SOSTDC1", "TBX2"],
         "gCap": ["GPIHBP1", "APLNR", "IL7R", "FCN3", "PLVAP", "EDN1"],
         "AT2": ["SFTPC", "SFTPA1", "SFTPA2", "NAPSA", "LAMP3", "ABCA3"]}
def load(p):
    lines = [l for l in gzip.open(f"{G}/GSE47460-{p}_series_matrix.txt.gz", "rt") if not l.startswith("!")]
    e = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0).dropna(how="all")
    e.index = e.index.astype(str)
    t = open(f"{G}/{p}_table.txt").read().split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    a = pd.read_csv(io.StringIO(t), sep="\t", dtype=str, quoting=3); a["ID"] = a["ID"].astype(str)
    sym = a.set_index("ID")["GENE_SYMBOL"].reindex(e.index)
    return e, sym
rows, mrows, canon_rows, mk_lists = [], [], [], {}
est = {}
for p in ["GPL14550", "GPL6480"]:
    e, sym = load(p); s = c[c.platform == p]; E = e[s.sample_id].apply(pd.to_numeric)
    E = E[sym.notna().values].groupby(sym.dropna().values).mean()
    common = R.index.intersection(E.index); Rc = R.loc[common]; lr = np.log2(Rc + 1)
    spec = {g: (lr[g] - lr.drop(columns=g).max(axis=1)) for g in groups}
    for nm in [10, 20, 50]:
        mks = {g: spec[g][(spec[g] > 1) & (Rc[g] >= 1)].sort_values(ascending=False).head(nm).index.tolist() for g in groups}
        if nm == 20: mk_lists[p] = mks
        for g in groups: mrows.append(dict(platform=p, n_requested=nm, group=g, n_used=len(mks[g])))
        Amat = np.vstack([(E.loc[mks[g]].values - np.log2(Rc.loc[mks[g], g].values[:, None] + 1)).mean(axis=0) for g in groups]).T
        for gam in [0.5, 0.7, 1.0, 1.5]:
            W = 2 ** (Amat / gam); P = W / W.sum(axis=1, keepdims=True)
            alv = P[:, [groups.index(x) for x in ["AT1", "AT2", "CapA", "CapB"]]].sum(axis=1) * 100
            est.setdefault((nm, gam), {}).update(dict(zip(s.sample_id, alv)))
    # canonical score: mean of within-platform z-scored log2 expression, markers fixed a priori
    Z = E.sub(E.mean(axis=1), axis=0).div(E.std(axis=1), axis=0)
    for k, gl in CANON.items():
        present = [g for g in gl if g in Z.index]
        canon_rows.append(dict(platform=p, set=k, genes_present=",".join(present), n=len(present)))
        est.setdefault(("canon", k), {}).update(dict(zip(s.sample_id, Z.loc[present].mean(axis=0))))
    allg = sum([[g for g in CANON[k] if g in Z.index] for k in ["AT1", "aCap", "gCap"]], [])
    est.setdefault(("canon", "AT1+aCap+gCap"), {}).update(dict(zip(s.sample_id, Z.loc[allg].mean(axis=0))))
    allg2 = allg + [g for g in CANON["AT2"] if g in Z.index]
    est.setdefault(("canon", "all four"), {}).update(dict(zip(s.sample_id, Z.loc[allg2].mean(axis=0))))
def meta(y, label):
    d = c.copy(); d["y"] = d.sample_id.map(y); b, se = [], []
    for p in ["GPL14550", "GPL6480"]:
        m = smf.ols(f"y~{F}", d[d.platform == p]).fit(); b.append(m.params.D10); se.append(m.bse.D10)
    b, se = np.array(b), np.array(se); w = 1/se**2; mb = (w*b).sum()/w.sum(); ms = 1/np.sqrt(w.sum())
    sdy = d.y.std(); 
    rows.append(dict(analysis=label, disc=round(b[0],3), rep=round(b[1],3), meta=round(mb,3), lo=round(mb-1.96*ms,3),
                     hi=round(mb+1.96*ms,3), p=float(f"{2*stats.norm.sf(abs(mb/ms)):.2g}"),
                     meta_per_SD_outcome=round(mb/sdy,3), Q_p=round(stats.chi2.sf((w*(b-mb)**2).sum(),1),2)))
# check reproduction of the published estimate
ch = pd.Series(est[(20, 1.0)]); o = orig.set_index("sample_id")[["AT1","AT2","CapA","CapB"]].sum(axis=1)*100
print("max abs diff vs published fractions:", float((ch - o.reindex(ch.index)).abs().max()))
for (k, v) in est.items():
    lab = f"dtangle-type, {k[0]} markers, gamma {k[1]}" if k[0] != "canon" else f"Canonical marker score (reference-free): {k[1]}"
    meta(v, lab)
res = pd.DataFrame(rows); res.to_csv(f"{OUT}/T17_deconv_robustness.csv", index=False)
# correlation of canonical score with fraction
cc = pd.DataFrame({"frac": pd.Series(est[(20,1.0)]), "canon": pd.Series(est[("canon","all four")])}).join(c.set_index("sample_id").platform)
print(cc.groupby("platform").apply(lambda x: x.frac.corr(x.canon, method="spearman")))
pd.DataFrame(canon_rows).to_csv(f"{OUT}/T17_canonical_sets.csv", index=False)
pd.DataFrame(mrows).to_csv(f"{OUT}/T17_marker_counts.csv", index=False)
ov = []
for g in groups:
    a_, b_ = set(mk_lists["GPL14550"][g]), set(mk_lists["GPL6480"][g])
    ov.append(dict(group=g, n_GPL14550=len(a_), n_GPL6480=len(b_), shared=len(a_ & b_), jaccard=round(len(a_&b_)/len(a_|b_),2) if a_|b_ else None,
                   markers_GPL14550=";".join(mk_lists["GPL14550"][g]), markers_GPL6480=";".join(mk_lists["GPL6480"][g])))
pd.DataFrame(ov).to_csv(f"{OUT}/T17_marker_lists_overlap.csv", index=False)
pd.set_option("display.width", 250); print(res.to_string(index=False)); print(pd.DataFrame(canon_rows).to_string(index=False))
print(pd.DataFrame(ov)[["group","n_GPL14550","n_GPL6480","shared","jaccard"]].to_string(index=False))
print(pd.DataFrame(mrows).pivot_table(index="group", columns=["platform","n_requested"], values="n_used"))
