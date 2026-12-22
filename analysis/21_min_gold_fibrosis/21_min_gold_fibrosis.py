"""Analyses added after co-author review (Supplemental Table S24):
(a) cell fractions and DLCO with and without adjustment for FEV1 and CT emphysema, on the scale of
    Ryu et al. (DLCO % predicted per 1 SD of the fraction), (b) GOLD grades 2-4 only,
(c) adjustment for fibrosis-related signals: fibroblast and airway-epithelial fractions and an
    aberrant basaloid gene score (mean within-platform z score).
Usage: python 21_min_gold_fibrosis.py <analysis_dir> <prepared_dir> <output_dir>
<prepared_dir> holds {platform}_expression.tsv.gz and {platform}_gene_annotation.tsv.gz built from the
GEO series matrix and platform tables (see README)."""
import sys, os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
A, PR, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
c = pd.read_csv(f"{A}/01_cohort/cohort_qc_177.tsv", sep="\t")
d = pd.read_csv(f"{A}/10_deconvolution/deconv_proportions_186.csv")
df = c.merge(d, on=["sample_id", "platform"])
df["Male"] = (df.Sex == "Male").astype(int); df["Current"] = (df.Smoking == "Current").astype(int)
df["Ever"] = 1 - df.Smoking.str.contains("Never", na=False).astype(int)
df["sq"] = np.sqrt(df.Emphysema); df["D10"] = df.DLCO / 10
alv = ["AT1", "AT2", "CapA", "CapB"]
df["alv"] = df[alv].sum(axis=1)
for g in alv + ["alv", "Macrophage", "Monocyte", "Fibroblast", "Airway_epi"]: df[f"{g}_pct"] = df[g] * 100
P = ["GPL14550", "GPL6480"]; F = "D10+FEV1+sq+Age+Male+Current"
# aberrant basaloid score (Adams et al. 2020); core 11 genes and a broader 19-gene version
core = ["KRT17", "TP63", "LAMB3", "LAMC2", "HMGA2", "MMP7", "CDKN2A", "GDF15", "EPHB2", "SOX9", "ITGB6"]
broad = core + ["VIM", "CDH2", "FN1", "COL1A1", "TNC", "CDKN1A", "CCND1", "MDM2"]
used = {}
for p in P:
    e = pd.read_csv(f"{PR}/{p}_expression.tsv.gz", sep="\t", index_col=0)
    a = pd.read_csv(f"{PR}/{p}_gene_annotation.tsv.gz", sep="\t", dtype=str).set_index("ID")["GENE_SYMBOL"]
    sym = a.reindex(e.index.astype(str))
    E = e[sym.notna().values].groupby(sym.dropna().values).mean()
    ids = df.loc[df.platform == p, "sample_id"]; E = E[ids]
    Z = E.sub(E.mean(axis=1), axis=0).div(E.std(axis=1), axis=0)
    for name, gs in [("abs_core", core), ("abs_broad", broad)]:
        g = [x for x in gs if x in Z.index]; used[(p, name)] = g
        df.loc[df.platform == p, name] = Z.loc[g].mean().reindex(ids).values
# within-platform standardisation of fractions (per 1 SD, as in Ryu et al.)
for g in alv + ["alv", "Macrophage", "Monocyte"]:
    df[f"z_{g}"] = df.groupby("platform")[g].transform(lambda x: (x - x.mean()) / x.std())
rows = []
def meta(section, label, y, form, term, data=df):
    b, s, n = [], [], []
    for p in P:
        dd = data[data.platform == p]; m = smf.ols(f"{y}~{form}", dd).fit()
        b.append(m.params[term]); s.append(m.bse[term]); n.append(int(m.nobs))
    b, s = np.array(b), np.array(s); w = 1 / s**2; mb = (w * b).sum() / w.sum(); ms = 1 / np.sqrt(w.sum())
    pv = 2 * stats.norm.sf(abs(mb / ms)); Q = (w * (b - mb) ** 2).sum()
    rows.append(dict(section=section, analysis=label, outcome=y, term=term, n=f"{n[0]}/{n[1]}",
                     GPL14550=round(b[0], 3), GPL6480=round(b[1], 3), meta=round(mb, 3),
                     lo=round(mb - 1.96 * ms, 3), hi=round(mb + 1.96 * ms, 3), p=float(f"{pv:.2g}"),
                     Q_p=round(stats.chi2.sf(Q, 1), 2)))
    return mb
# (a) DLCO ~ z(fraction) + covariates; nested adjustment sets
sets = {"M0 age, sex, current smoking": "Age+Male+Current", "M1 + FEV1": "Age+Male+Current+FEV1",
        "M2 + sqrt %LAA-950": "Age+Male+Current+sq", "M3 + both (main)": "Age+Male+Current+FEV1+sq",
        "M0 with ever smoking": "Age+Male+Ever"}
for g in ["alv", "AT1", "CapA", "CapB", "AT2", "Macrophage", "Monocyte"]:
    for k, f in sets.items():
        meta("a", f"{g}: {k}", "DLCO", f"z_{g}+{f}", f"z_{g}")
# manuscript scale (fraction ~ DLCO/10) with and without FEV1 and emphysema
meta("a2", "alveolar-capillary %: unadjusted for FEV1/emphysema", "alv_pct", "D10+Age+Male+Current", "D10")
meta("a2", "alveolar-capillary %: main model", "alv_pct", F, "D10")
for k in ["M0", "M3"]:
    r2 = []
    for p in P:
        dd = df[df.platform == p]
        r2.append(smf.ols("DLCO~" + ("Age+Male+Current" if k == "M0" else "Age+Male+Current+FEV1+sq"), dd).fit().rsquared)
    rows.append(dict(section="a3", analysis=f"R2 of DLCO model {k}", GPL14550=round(r2[0], 3), GPL6480=round(r2[1], 3)))
# (b) GOLD 2-4
g24 = df[df.GOLD.str.contains("Moderate|Severe", na=False)]
for y in ["alv_pct", "AT1_pct", "CapA_pct", "CapB_pct", "AT2_pct", "Macrophage_pct"]:
    meta("b", f"GOLD 2-4: {y}", y, F, "D10", data=g24)
for y in ["Macrophage"]:
    meta("b", "GOLD 2-4: macrophage, DLCO per 1 SD, M0", "DLCO", "z_Macrophage+Age+Male+Current", "z_Macrophage", data=g24)
# (c) fibrosis-related adjustment
for lab, extra in [("none", ""), ("+ fibroblast fraction", "+Fibroblast_pct"), ("+ airway epithelial fraction", "+Airway_epi_pct"),
                   ("+ both fractions", "+Fibroblast_pct+Airway_epi_pct"), ("+ aberrant basaloid score (11 genes)", "+abs_core"),
                   ("+ aberrant basaloid score (19 genes)", "+abs_broad")]:
    meta("c", f"All: {lab}", "alv_pct", F + extra, "D10")
    meta("c", f"GOLD 2-4: {lab}", "alv_pct", F + extra, "D10", data=g24)
for s in ["abs_core", "abs_broad", "Fibroblast_pct", "Airway_epi_pct"]:
    meta("c2", f"{s} as outcome (main model)", s, F, "D10")
cor = []
for p in P:
    dd = df[df.platform == p]
    for s in ["abs_core", "abs_broad"]:
        rho, pv = stats.spearmanr(dd[s], dd.alv_pct); cor.append(dict(platform=p, score=s, n_genes=len(used[(p, s)]),
                   genes=" ".join(used[(p, s)]), rho_with_alv=round(rho, 2), p=float(f"{pv:.2g}")))
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/T21_min_gold_fibrosis.csv", index=False)
pd.DataFrame(cor).to_csv(f"{OUT}/T21_score_genes_correlation.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(R.to_string()); print(pd.DataFrame(cor).drop(columns="genes").to_string()); print(g24.groupby("platform").size(), g24.GOLD.value_counts())
