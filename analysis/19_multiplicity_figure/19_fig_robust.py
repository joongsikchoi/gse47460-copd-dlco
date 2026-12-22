"""New Figure 5: alveolar-capillary fraction and DLCO by CT emphysema and across model and estimator choices.
Usage: python 19_fig_robust.py <out16 dir> <out17 dir> <out png>"""
import sys, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
a, b, out = sys.argv[1:4]
r = pd.read_csv(f"{a}/T16_reviewer_meta.csv"); d = pd.read_csv(f"{b}/T17_deconv_robustness.csv")
def get(df, lab): x = df[df.analysis == lab].iloc[0]; return x.meta, x.lo, x.hi, x.p, x.n if "n" in x else ""
A = [("All patients (118/59)", "Main model"),
     ("%LAA-950 < 5% (55/24)", "%LAA-950 < 5%"), ("%LAA-950 ≥ 5% (63/35)", "%LAA-950 >= 5%"),
     ("Emphysema tertile 1 (40/20)", "Emphysema tertile 1 (within platform)"),
     ("Emphysema tertile 2 (39/19)", "Emphysema tertile 2 (within platform)"),
     ("Emphysema tertile 3 (39/20)", "Emphysema tertile 3 (within platform)")]
B = [("Main model", "Main model", r), ("Emphysema as cubic spline", "Emphysema as natural cubic spline (df=4)", r),
     ("Emphysema as tertiles", "Emphysema as tertile categories", r), ("+ FVC", "+ FVC % predicted", r),
     ("FEV1/FVC instead of FEV1", "FEV1/FVC instead of FEV1", r), ("Upper-lobe samples only", "Upper-lobe samples only", r),
     ("Other lobes only", "Other lobes only", r),
     ("10 markers, γ = 1", "dtangle-type, 10 markers, gamma 1.0", d), ("50 markers, γ = 1", "dtangle-type, 50 markers, gamma 1.0", d),
     ("20 markers, γ = 0.7", "dtangle-type, 20 markers, gamma 0.7", d), ("20 markers, γ = 1.5", "dtangle-type, 20 markers, gamma 1.5", d)]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.9))
def panel(axx, items, title, letter):
    for i, it in enumerate(items):
        lab, key = it[0], it[1]; df = it[2] if len(it) > 2 else r
        m, lo, hi, p, _ = get(df, key); y = len(items) - 1 - i
        col = "#1f5fbf" if p < 0.05 else "#8a8a8a"
        axx.plot([lo, hi], [y, y], color=col, lw=1.6); axx.plot(m, y, "o", color=col, ms=5)
        axx.text(1.02, y, f"p = {p:.2g}", transform=axx.get_yaxis_transform(), va="center", fontsize=8, color=col)
    axx.set_yticks(range(len(items))); axx.set_yticklabels([it[0] for it in items][::-1])
    axx.axvline(0, ls=":", color="k", lw=0.8); axx.set_title(title, fontsize=9.5, loc="left")
    axx.set_xlabel("Change in alveolar-capillary fraction (points)\nper +10 DLCO points, meta 95% CI")
    axx.text(-0.02, 1.06, letter, transform=axx.transAxes, fontsize=13, fontweight="bold", ha="right")
panel(ax[0], A, "By whole-lung CT emphysema", "A")
panel(ax[1], B, "Model and estimator choices (n = 118/59)", "B")
ax[1].axhline(3.5, color="#cccccc", lw=0.6)
fig.savefig(out, dpi=300, bbox_inches="tight")
