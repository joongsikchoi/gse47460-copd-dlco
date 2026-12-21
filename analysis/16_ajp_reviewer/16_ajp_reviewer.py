"""Additional analyses for the AJP-Lung revision (mock review R1.1, R1.2, R1.3, R1.5, R1.9, R2.4).
Usage: python 16_ajp_reviewer.py <analysis_dir> <output_dir>"""
import sys, os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
A, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
c = pd.read_csv(f"{A}/01_cohort/cohort_qc_177.tsv", sep="\t")
d = pd.read_csv(f"{A}/10_deconvolution/deconv_proportions_186.csv")
df = c.merge(d, on=["sample_id", "platform"])
df["Male"] = (df.Sex == "Male").astype(int); df["Current"] = (df.Smoking == "Current").astype(int)
df["sq"] = np.sqrt(df.Emphysema); df["D10"] = df.DLCO / 10
df["upper"] = df.title.str.extract(r"LT\d{6}(\w\w)")[0].isin(["RU", "LU"]).astype(int)
df["ratio"] = df.FEV1 / df.FVC  # ratio of % predicted values (approximation, see note)
groups = ["AT1","AT2","CapA","CapB","VE_other","Lymphatic","Fibroblast","SMC_Pericyte","Mesothelial",
          "Airway_epi","Ciliated","Monocyte","DC","Mast","T_NK","B_Plasma","Macrophage"]
alv = ["AT1","AT2","CapA","CapB"]
df["alv_pct"] = df[alv].sum(axis=1) * 100
P = ["GPL14550", "GPL6480"]
F = "D10+FEV1+sq+Age+Male+Current"
rows = []
def fit(y, data, form, term="D10", cov="nonrobust"):
    m = smf.ols(f"{y}~{form}", data).fit(cov_type=cov)
    return m.params[term], m.bse[term], m
def meta(label, y="alv_pct", data=df, form=F, term="D10", section=""):
    b, s, n = [], [], []
    for p in P:
        dd = data[data.platform == p]; bb, ss, _ = fit(y, dd, form, term); b.append(bb); s.append(ss); n.append(len(dd))
    b, s = np.array(b), np.array(s); w = 1/s**2; mb = (w*b).sum()/w.sum(); ms = 1/np.sqrt(w.sum())
    p = 2*stats.norm.sf(abs(mb/ms)); Q = (w*(b-mb)**2).sum()
    rows.append(dict(section=section, analysis=label, n=f"{n[0]}/{n[1]}", disc=round(b[0],3), rep=round(b[1],3),
                     meta=round(mb,3), lo=round(mb-1.96*ms,3), hi=round(mb+1.96*ms,3), p=float(f"{p:.2g}"),
                     Q_p=round(stats.chi2.sf(Q,1),2)))
meta("Main model", section="ref")
# R1.1 emphysema
meta("%LAA-950 < 5%", data=df[df.Emphysema < 5], section="R1.1a")
meta("%LAA-950 >= 5%", data=df[df.Emphysema >= 5], section="R1.1a")
t = df.groupby("platform").Emphysema.transform(lambda x: pd.qcut(x, 3, labels=False))
df["emph_t"] = t
for k in range(3):
    meta(f"Emphysema tertile {k+1} (within platform)", data=df[df.emph_t == k], section="R1.1a")
meta("DLCO x sqrt(emphysema) interaction term", form=F+"+D10:sq", term="D10:sq", section="R1.1b")
meta("Emphysema as natural cubic spline (df=4)", form="D10+FEV1+cr(Emphysema,df=4)+Age+Male+Current", section="R1.1c")
meta("Emphysema as tertile categories", form="D10+FEV1+C(emph_t)+Age+Male+Current", section="R1.1c")
meta("Emphysema untransformed + squared", form="D10+FEV1+Emphysema+I(Emphysema**2)+Age+Male+Current", section="R1.1c")
# R1.2 lung volume
meta("+ FVC % predicted", form=F+"+FVC", section="R1.2")
meta("FEV1/FVC instead of FEV1", form="D10+ratio+sq+Age+Male+Current", section="R1.2")
meta("FEV1 + FEV1/FVC", form=F+"+ratio", section="R1.2")
# R1.9 lobe
meta("Upper-lobe samples only", data=df[df.upper == 1], section="R1.9")
meta("Other lobes only", data=df[df.upper == 0], section="R1.9")
meta("DLCO x upper-lobe interaction term", form=F+"+upper+D10:upper", term="D10:upper", section="R1.9")
# R1.3 compositional: CLR of each of 17 groups
eps = 1e-6
lg = np.log(df[groups].clip(lower=eps)); clr = lg.sub(lg.mean(axis=1), axis=0)
for g in groups: df[f"clr_{g}"] = clr[g]
# ilr balance: alveolar-capillary vs all other groups (pivot balance)
oth = [g for g in groups if g not in alv]; r, s_ = len(alv), len(oth)
df["ilr_alv"] = np.sqrt(r*s_/(r+s_)) * (lg[alv].mean(axis=1) - lg[oth].mean(axis=1))
meta("ilr balance: alveolar-capillary (4) vs other (13)", y="ilr_alv", section="R1.3")
for name, sub in [("immune", ["Monocyte","DC","Mast","T_NK","B_Plasma","Macrophage"]),
                  ("stromal/vascular", ["Fibroblast","SMC_Pericyte","VE_other","Lymphatic","Mesothelial"]),
                  ("airway epithelial", ["Airway_epi","Ciliated"])]:
    col = "bal_" + name.split("/")[0].replace(" ", "_")
    df[col] = np.sqrt(r*len(sub)/(r+len(sub))) * (lg[alv].mean(axis=1) - lg[sub].mean(axis=1))
    meta(f"ilr balance: alveolar-capillary vs {name}", y=col, section="R1.3")
for g in groups: meta(f"CLR {g}", y=f"clr_{g}", section="R1.3 CLR")
# R2.4 pooled model
pooled = []
for cov in ["nonrobust", "HC3"]:
    b, s, m = fit("alv_pct", df, F+"+C(platform)", cov=cov)
    pooled.append(dict(model=f"pooled + platform, {cov}", beta=b, se=s, p=m.pvalues["D10"]))
    m2 = smf.ols(f"alv_pct~{F}+C(platform)+D10:C(platform)", df).fit(cov_type=cov)
    k = [x for x in m2.params.index if x.startswith("D10:")][0]
    pooled.append(dict(model=f"DLCO x platform interaction, {cov}", beta=m2.params[k], se=m2.bse[k], p=m2.pvalues[k]))
# Freedman-Lane permutation p for pooled composite
rng = np.random.default_rng(20261220)
red = smf.ols(f"alv_pct~FEV1+sq+Age+Male+Current+C(platform)", df).fit()
full = smf.ols(f"alv_pct~{F}+C(platform)", df).fit(); t0 = full.tvalues["D10"]
X = full.model.exog; names = full.model.exog_names; j = names.index("D10")
XtXi = np.linalg.inv(X.T @ X); cnt = 0; B = 10000
for _ in range(B):
    ystar = red.fittedvalues.values + rng.permutation(red.resid.values)
    beta = XtXi @ X.T @ ystar; res = ystar - X @ beta
    s2 = res @ res / (len(ystar) - X.shape[1]); tt = beta[j] / np.sqrt(s2 * XtXi[j, j])
    cnt += abs(tt) >= abs(t0)
pooled.append(dict(model=f"Freedman-Lane permutation ({B}), pooled", beta=full.params["D10"], se=full.bse["D10"], p=(cnt+1)/(B+1)))
# R1.5 partial R2 of the fraction for adjusted DLCO
pr = []
for p in P:
    dd = df[df.platform == p]
    m0 = smf.ols("DLCO~FEV1+sq+Age+Male+Current", dd).fit(); m1 = smf.ols("DLCO~FEV1+sq+Age+Male+Current+alv_pct", dd).fit()
    pr.append(dict(platform=p, n=len(dd), R2_clin=m0.rsquared, R2_with_fraction=m1.rsquared,
                   partial_R2=(m0.ssr - m1.ssr)/m0.ssr, mean_fraction_pct=dd.alv_pct.mean(), sd_fraction_pct=dd.alv_pct.std()))
res = pd.DataFrame(rows); pooled = pd.DataFrame(pooled); pr = pd.DataFrame(pr)
res.to_csv(f"{OUT}/T16_reviewer_meta.csv", index=False); pooled.to_csv(f"{OUT}/T16_pooled.csv", index=False)
pr.to_csv(f"{OUT}/T16_partialR2.csv", index=False)
pd.set_option("display.width", 250); print(res.to_string(index=False)); print(pooled.to_string(index=False)); print(pr.to_string(index=False))
print(df.groupby("platform").apply(lambda x: pd.Series(dict(n_lt5=(x.Emphysema<5).sum(), upper=x.upper.sum()))))
