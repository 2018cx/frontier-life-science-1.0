"""Figures for link 1 (DepMap)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

df = pd.read_pickle("/app/analysis/depmap24q2_permodel.pkl")
esr = df.loc[df.lineage == "Breast", "expr_ESR1"].dropna().values
o = np.sort(esr); thr = (o[np.argmax(np.diff(o))] + o[np.argmax(np.diff(o)) + 1]) / 2
df["ER"] = np.where(df.expr_ESR1.isna(), "ESR1 n/a", np.where(df.expr_ESR1 > thr, "ER+", "ER-"))
df["RB1_lof"] = ((df.mut_RB1.fillna(0) > 0) | (df.cn_RB1 < 0.3)).astype(float)
df["MTAP_lof"] = ((df.mut_MTAP.fillna(0) > 0) | (df.cn_MTAP < 0.3)).astype(float)
b = df[(df.lineage == "Breast") & df.PRMT5.notna()].copy()
b["group"] = b.ER + ", " + np.where(b.RB1_lof == 1, "RB1 loss", "RB1 intact")
order = ["ER+, RB1 intact", "ER-, RB1 intact", "ER-, RB1 loss", "ESR1 n/a, RB1 intact"]
order = [g for g in order if (b.group == g).any()]
fig, ax = plt.subplots(figsize=(7.5, 4.2))
rng = np.random.default_rng(1)
for i, g in enumerate(order):
    v = b.loc[b.group == g, "PRMT5"].values
    ax.boxplot([v], positions=[i], widths=0.5, showfliers=False, medianprops=dict(color="k"))
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=28, zorder=3,
               color="crimson" if g.startswith("ER+") else ("darkorange" if "loss" in g else "steelblue"))
    ax.text(i, 0.08, f"n={len(v)}\nmean {v.mean():.2f}", ha="center", fontsize=8)
ax.axhline(b.mean_common_essential.mean(), ls="--", color="grey", lw=1)
ax.text(len(order) - 0.5, b.mean_common_essential.mean() + 0.03, "common-essential control genes", ha="right", fontsize=7, color="grey")
ax.axhline(0, color="k", lw=0.5)
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=8)
ax.set_ylabel("PRMT5 Chronos gene effect (more negative = stronger dependency)")
ax.set_ylim(0.25, -2.3)
ax.set_title("Breast lines, DepMap 24Q2 (Avana)", fontsize=10)
fig.tight_layout(); fig.savefig("/app/analysis/figures/fig_breast_PRMT5_by_ER_RB1.png", dpi=150)

def ci(v):
    v = v[~np.isnan(v)]; return 1.96 * v.std(ddof=1) / np.sqrt(len(v))
fig, axs = plt.subplots(1, 2, figsize=(8, 3.6))
for ax, (lab, col, title) in zip(axs, [("RB1_lof", "PRMT5", "RB1 loss-of-function vs other lines"),
                                       ("MTAP_lof", "PRMT5", "MTAP loss-of-function vs other lines (positive control)")]):
    for j, (src, nm) in enumerate([("Avana (PRMT5)", None), ("KY (PRMT5_Screen_KY01)", None)]):
        s = df[lab] if False else None
        colname = "PRMT5" if j == 0 else "PRMT5_Screen_KY01"
        x = df[df[colname].notna()]
        m1 = x.loc[x[lab] == 1, colname]; m0 = x.loc[x[lab] == 0, colname]
        ax.bar([j - 0.18, j + 0.18], [m1.mean(), m0.mean()], yerr=[ci(m1.values), ci(m0.values)], width=0.34,
               color=["crimson", "steelblue"], capsize=3)
        ax.text(j - 0.18, m1.mean() + 0.05, f"{m1.mean():.2f}\nn={len(m1)}", ha="center", fontsize=7)
        ax.text(j + 0.18, m0.mean() + 0.05, f"{m0.mean():.2f}\nn={len(m0)}", ha="center", fontsize=7)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Avana", "KY (Sanger)"])
    ax.set_ylabel("PRMT5 gene effect"); ax.set_ylim(0, -1.5); ax.axhline(0, color="k", lw=0.5)
    ax.set_title(title, fontsize=9)
fig.tight_layout(); fig.savefig("/app/analysis/figures/fig_pancancer_RB1_MTAP_loss.png", dpi=150)

fig, ax = plt.subplots(figsize=(5.2, 4))
for g, c in [("ER+", "crimson"), ("ER-", "steelblue"), ("ESR1 n/a", "grey")]:
    s = b[b.ER == g]
    ax.scatter(s.expr_RB1, s.PRMT5, color=c, label=f"{g} (n={len(s)})", s=30, alpha=0.8)
ax.set_xlabel("RB1 expression, log2(TPM+1)"); ax.set_ylabel("PRMT5 gene effect")
ax.set_title("Breast lines: PRMT5 dependency vs RB1 expression", fontsize=9); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig("/app/analysis/figures/fig_breast_PRMT5_vs_RB1expr.png", dpi=150)
print("figures written")
