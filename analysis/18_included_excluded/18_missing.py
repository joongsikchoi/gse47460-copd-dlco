"""R2.7: included vs excluded COPD patients; R1.4: any ILD annotation among COPD samples.
Usage: python 18_missing.py <geo dir> <repo analysis dir> <out dir>"""
import sys, os, gzip, numpy as np, pandas as pd
from scipy import stats
G, A, OUT = sys.argv[1:4]
recs = []
for p in ["GPL14550", "GPL6480"]:
    hdr = {}
    for l in gzip.open(f"{G}/GSE47460-{p}_series_matrix.txt.gz", "rt"):
        if l.startswith("!series_matrix_table_begin"): break
        if l.startswith("!Sample_geo_accession") or l.startswith("!Sample_title") or l.startswith("!Sample_characteristics_ch1"):
            k = l.split("\t")[0]; v = [x.strip().strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            hdr.setdefault(k, []).append(v)
    ids = hdr["!Sample_geo_accession"][0]; titles = hdr["!Sample_title"][0]
    for i, s in enumerate(ids):
        r = dict(sample_id=s, platform=p, title=titles[i])
        for row in hdr["!Sample_characteristics_ch1"]:
            if row[i] and ":" in row[i]:
                k, v = row[i].split(":", 1); r[k.strip()] = v.strip()
        recs.append(r)
m = pd.DataFrame(recs)
print(m.columns.tolist()); print(m["disease state"].value_counts())
copd = m[m["disease state"].str.contains("COPD|Chronic Obstructive", case=False)].copy()
print("COPD arrays:", len(copd), "unique titles", copd.title.str[:8].nunique())
num = {"age": "age", "%predicted fev1 (pre-bd)": "FEV1", "%predicted fvc (pre-bd)": "FVC", "%predicted dlco": "DLCO", "%emphysema (f-950)": "Emph"}
for k, v in num.items(): copd[v] = pd.to_numeric(copd.get(k), errors="coerce")
inc = set(pd.read_csv(f"{A}/01_cohort/cohort_main_186.tsv", sep="\t").sample_id)
copd["included"] = copd.sample_id.isin(inc)
print("included found:", copd.included.sum())
rows = []
def cont(v):
    a, b = copd.loc[copd.included, v].dropna(), copd.loc[~copd.included, v].dropna()
    rows.append(dict(variable=v, included=f"{a.mean():.1f} ± {a.std():.1f} (n={len(a)})", excluded=f"{b.mean():.1f} ± {b.std():.1f} (n={len(b)})" if len(b) else "n=0",
                     p=f"{stats.mannwhitneyu(a, b).pvalue:.2g}" if len(b) > 1 else ""))
for v in ["age", "FEV1", "FVC", "DLCO", "Emph"]: cont(v)
def cat(col, lab):
    t = pd.crosstab(copd[col].fillna("missing"), copd.included)
    for lvl in t.index:
        rows.append(dict(variable=f"{lab}: {lvl}", included=f"{t.loc[lvl, True]} ({100*t.loc[lvl, True]/t[True].sum():.0f}%)",
                         excluded=f"{t.loc[lvl, False]} ({100*t.loc[lvl, False]/t[False].sum():.0f}%)", p=""))
    rows[-len(t.index)]["p"] = f"{stats.chi2_contingency(t)[1]:.2g}"
cat("Sex", "Sex"); cat("smoker?", "Smoking"); cat("gold stage", "GOLD"); cat("platform", "Platform")
miss = copd.loc[~copd.included, ["FEV1", "FVC", "DLCO", "Emph", "age", "Sex", "smoker?"]].isna().sum()
print("Missing among excluded:\n", miss)
ild = [c for c in copd.columns if "ild" in c.lower()]
print("ILD columns among COPD:", ild, copd[ild].notna().sum().to_dict() if ild else {})
out = pd.DataFrame(rows); out.to_csv(f"{OUT}/T18_included_vs_excluded.csv", index=False); print(out.to_string(index=False))
