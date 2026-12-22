"""Specificity analysis: the alveolar-capillary fraction and DLCO in GSE47460 control and ILD patients,
with the COPD estimator (same reference, 20 markers, gamma = 1) applied to all arrays.
Usage: python 20_control_ild.py <geo dir> <repo analysis dir> <out dir>"""
import sys, os, gzip, io, json, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
G, A, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
ref = json.load(open(f"{A}/10_deconvolution/gse136831_reference_markers.json")); groups = ref["groups"]
R = pd.DataFrame(ref["mean_cp10k"], index=ref["genes"], columns=groups); R = R[~R.index.duplicated()]
alv = ["AT1", "AT2", "CapA", "CapB"]; strom = ["Fibroblast", "SMC_Pericyte"]
imm = ["Monocyte", "DC", "Mast", "T_NK", "B_Plasma", "Macrophage"]
meta_rows, fr = [], []
for p in ["GPL14550", "GPL6480"]:
    hdr = {}; lines = []
    for l in gzip.open(f"{G}/GSE47460-{p}_series_matrix.txt.gz", "rt"):
        if l.startswith("!Sample_geo_accession") or l.startswith("!Sample_title") or l.startswith("!Sample_characteristics_ch1"):
            hdr.setdefault(l.split("\t")[0], []).append([x.strip().strip('"') for x in l.rstrip("\n").split("\t")[1:]])
        elif not l.startswith("!"): lines.append(l)
    ids = hdr["!Sample_geo_accession"][0]; titles = hdr["!Sample_title"][0]
    for i, s in enumerate(ids):
        r = dict(sample_id=s, platform=p, title=titles[i])
        for row in hdr["!Sample_characteristics_ch1"]:
            if row[i] and ":" in row[i]: k, v = row[i].split(":", 1); r[k.strip()] = v.strip()
        meta_rows.append(r)
    e = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0).dropna(how="all"); e.index = e.index.astype(str)
    t = open(f"{G}/{p}_table.txt").read().split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    a = pd.read_csv(io.StringIO(t), sep="\t", dtype=str, quoting=3); a["ID"] = a["ID"].astype(str)
    sym = a.set_index("ID")["GENE_SYMBOL"].reindex(e.index)
    E = e.apply(pd.to_numeric)[sym.notna().values].groupby(sym.dropna().values).mean()
    common = R.index.intersection(E.index); Rc = R.loc[common]; lr = np.log2(Rc + 1)
    mks = {}
    for g in groups:
        spec = lr[g] - lr.drop(columns=g).max(axis=1)
        mks[g] = spec[(spec > 1) & (Rc[g] >= 1)].sort_values(ascending=False).head(20).index.tolist()
    Am = np.vstack([(E.loc[mks[g]].values - np.log2(Rc.loc[mks[g], g].values[:, None] + 1)).mean(axis=0) for g in groups]).T
    W = 2 ** Am; P = W / W.sum(axis=1, keepdims=True)
    d = pd.DataFrame(P, columns=groups); d.insert(0, "sample_id", E.columns); d["platform"] = p
    # medcor within platform x disease group computed later
    C = np.corrcoef(E.values.T); np.fill_diagonal(C, np.nan); d["medcor_all"] = np.nanmedian(C, axis=1)
    fr.append(d)
M = pd.DataFrame(meta_rows); D = pd.concat(fr).merge(M, on=["sample_id", "platform"])
num = {"age": "Age", "%predicted fev1 (pre-bd)": "FEV1", "%predicted fvc (pre-bd)": "FVC", "%predicted dlco": "DLCO", "%emphysema (f-950)": "Emph"}
for k, v in num.items(): D[v] = pd.to_numeric(D.get(k), errors="coerce")
D["Male"] = D.Sex.str.contains("Male").astype(int); D["Current"] = D["smoker?"].fillna("").str.contains("Current").astype(int)
D["smk_known"] = D["smoker?"].notna()
D["group"] = D["disease state"].map({"Control": "Control", "Interstitial lung disease": "ILD", "Chronic Obstructive Lung Disease": "COPD"})
D["alv_pct"] = D[alv].sum(axis=1) * 100; D["strom_pct"] = D[strom].sum(axis=1) * 100; D["imm_pct"] = D[imm].sum(axis=1) * 100
D["D10"] = D.DLCO / 10; D["sq"] = np.sqrt(D.Emph.clip(lower=0))
D["ratio"] = D.FEV1 / D.FVC
# outlier rule within platform x group (Q1 - 3 IQR of median correlation; correlations over all genes)
def flag(x):
    q1, q3 = x.quantile([.25, .75]); return x < q1 - 3 * (q3 - q1)
D["outlier"] = D.groupby(["platform", "group"]).medcor_all.transform(flag)
check = pd.read_csv(f"{A}/10_deconvolution/deconv_proportions_186.csv").set_index("sample_id")
chk = D.set_index("sample_id").loc[check.index, "AT1"] - check.AT1
print("COPD fractions reproduce:", float(chk.abs().max()))
rows = []
def meta(label, grp, y, form, data):
    b, s, n = [], [], []
    for p in ["GPL14550", "GPL6480"]:
        dd = data[data.platform == p]
        if len(dd) < 15: continue
        m = smf.ols(f"{y}~{form}", dd).fit(); b.append(m.params.D10); s.append(m.bse.D10); n.append(f"{p[3:]}:{len(dd)}")
    b, s = np.array(b), np.array(s); w = 1/s**2; mb = (w*b).sum()/w.sum(); ms = 1/np.sqrt(w.sum())
    Qp = stats.chi2.sf((w*(b-mb)**2).sum(), len(b)-1) if len(b) > 1 else np.nan
    rows.append(dict(group=grp, outcome=y, analysis=label, n=" ".join(n), per_platform=" / ".join(f"{x:.2f}" for x in b),
                     meta=round(mb, 3), lo=round(mb-1.96*ms, 3), hi=round(mb+1.96*ms, 3), p=float(f"{2*stats.norm.sf(abs(mb/ms)):.2g}"), Q_p=round(Qp, 2) if Qp == Qp else ""))
full = "D10+FEV1+sq+Age+Male+Current"; noemph = "D10+FEV1+Age+Male+Current"; ild = "D10+FVC+Age+Male+Current"
for grp in ["COPD", "Control", "ILD"]:
    g = D[(D.group == grp) & D.smk_known]
    print(grp, "n", len(g), "DLCO avail", g.DLCO.notna().sum(), "emph avail", g.Emph.notna().sum(), "FEV1", g.FEV1.notna().sum(), "FVC", g.FVC.notna().sum())
    for y in ["alv_pct", "strom_pct", "imm_pct"]:
        cc = g.dropna(subset=["DLCO", "FEV1", "Emph", "Age"])
        meta("FEV1 + emphysema (main model), all arrays", grp, y, full, cc)
        meta("FEV1 + emphysema, outliers excluded", grp, y, full, cc[~cc.outlier])
        cc2 = g.dropna(subset=["DLCO", "FEV1", "Age"])
        meta("FEV1, no emphysema term", grp, y, noemph, cc2)
        if grp == "ILD":
            cc3 = g.dropna(subset=["DLCO", "FVC", "Age"])
            meta("FVC instead of FEV1 (restrictive disease)", grp, y, ild, cc3)
res = pd.DataFrame(rows); res.to_csv(f"{OUT}/T20_control_ild.csv", index=False)
desc = D[D.smk_known].groupby("group")[["Age", "DLCO", "FEV1", "FVC", "Emph", "alv_pct", "strom_pct"]].agg(["mean", "std", "count"]).round(1)
desc.to_csv(f"{OUT}/T20_group_description.csv")
D[["sample_id", "platform", "group", "outlier", "alv_pct", "strom_pct", "imm_pct"]].to_csv(f"{OUT}/T20_fractions_582.csv", index=False)
pd.set_option("display.width", 250); print(res.to_string(index=False)); print(desc.T.to_string())
