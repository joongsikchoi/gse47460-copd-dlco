"""Composite alveolar-capillary total and its 17 components under one multiple-testing correction (Supplemental Table S20).
Usage: python 19_multiplicity.py <analysis_dir> <output_dir>"""
import sys, pandas as pd
from statsmodels.stats.multitest import multipletests
A, OUT = sys.argv[1:3]
g = pd.read_csv(f"{A}/13_reviewer/G_cellgroups_multiplicity.csv")
g["BH18"] = multipletests(g.meta_p, method="fdr_bh")[1]; g["Holm18"] = multipletests(g.meta_p, method="holm")[1]
g[["group", "meta_beta", "meta_p", "BH_17groups", "BH18", "Holm18"]].to_csv(f"{OUT}/T19_multiplicity18.csv", index=False)
