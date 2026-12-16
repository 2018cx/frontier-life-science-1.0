"""Create compact figures from the analyzed data (no external summary values)."""
from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("/app")
OUT = ROOT / "analysis"
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})


def asm_figure():
    expression = pd.read_csv(OUT / "GSE58434_receptor_baseline_expression.tsv", sep="\t")
    effects = pd.read_csv(OUT / "GSE58434_salbutamol_vs_baseline.tsv", sep="\t")
    convergence = pd.read_csv(OUT / "salbutamol_effect_convergence.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    rng = np.random.default_rng(42)
    genes = ["ADRB1", "ADRB2", "ADRB3"]
    for i, gene in enumerate(genes):
        vals = expression.loc[expression["gene_short_name"] == gene, "FPKM"].to_numpy()
        axes[0].scatter(i + rng.uniform(-.13, .13, len(vals)), np.maximum(vals, .005),
                        s=20, alpha=.65, color=["#777777", "#0072B2", "#777777"][i])
        axes[0].plot([i - .22, i + .22], [np.median(vals)] * 2, color="black", lw=1.5)
    axes[0].set_yscale("log")
    axes[0].set_xticks(range(3), genes)
    axes[0].set_ylabel("Baseline FPKM (log scale; floor 0.005)")
    axes[0].set_title("A  Receptor transcripts in 18 ASM donors")

    y = -np.log10(effects["FDR"].clip(lower=1e-300))
    major = (effects["FDR"] < .05) & (effects["mean_log2_effect"].abs() >= 1)
    axes[1].scatter(effects.loc[~major, "mean_log2_effect"], y[~major], s=4,
                    alpha=.18, color="#777777", rasterized=True)
    axes[1].scatter(effects.loc[major, "mean_log2_effect"], y[major], s=22,
                    color="#D55E00", label="FDR < 0.05 and |log2FC| ≥ 1")
    for gene in ["FOS", "EGR1", "P4HA3", "SCARA5", "IL6"]:
        row = effects[effects["gene"] == gene].iloc[0]
        axes[1].annotate(gene, (row["mean_log2_effect"], -np.log10(row["FDR"])),
                         xytext=(3, 3), textcoords="offset points", fontsize=7)
    axes[1].axvline(0, color="black", lw=.5)
    axes[1].axhline(-np.log10(.05), color="black", lw=.5, ls="--")
    axes[1].set_xlabel("Salbutamol − baseline, mean log2(FPKM+1)")
    axes[1].set_ylabel("−log10 FDR")
    axes[1].set_title("B  Paired perturbation in GSE58434")
    axes[1].legend(frameon=False, fontsize=7, loc="lower left")

    x = convergence["mean_log2_effect_GSE58434"]
    y2 = convergence["mean_log2_effect_GSE52778"]
    axes[2].scatter(x, y2, s=4, alpha=.15, color="#777777", rasterized=True)
    axes[2].axhline(0, color="black", lw=.5)
    axes[2].axvline(0, color="black", lw=.5)
    axes[2].set_xlabel("Effect in GSE58434 (18 donors)")
    axes[2].set_ylabel("Effect in GSE52778 (unpaired, 4 vs 4)")
    axes[2].set_title("C  No transcriptomic convergence")
    axes[2].text(.03, .97, "Pearson r = −0.061\nSpearman ρ = −0.004",
                 transform=axes[2].transAxes, va="top", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "asm_evidence.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def qhts_figure():
    raw1 = pd.read_csv(OUT / "adrb2_qhts_salbutamol_raw_curves.tsv", sep="\t")
    raw2 = pd.read_csv(OUT / "adrb2_qhts_second_substance_raw_curves.tsv", sep="\t")
    fit1 = pd.read_csv(OUT / "adrb2_qhts_salbutamol_baseline_fixed_fits.tsv", sep="\t")
    fit2 = pd.read_csv(OUT / "adrb2_qhts_second_substance_fits.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    colors = ["#0072B2", "#D55E00"]
    for raw, fit, color, label in [
        (raw1, fit1, colors[0], "SID 144207998"),
        (raw2, fit2, colors[1], "SID 170465034"),
    ]:
        for rep, group in raw.groupby("replicate"):
            ax.scatter(group["concentration_uM"], group["response"], s=15,
                       color=color, alpha=.35)
        for _, row in fit.iterrows():
            x = np.logspace(-3.5, 2, 300)
            log_ec50 = np.log10(row["EC50_uM"] / 1e6)
            xx = np.log10(x / 1e6)
            y = row["top"] / (1 + 10 ** ((log_ec50 - xx) * row["hill"]))
            ax.plot(x, y, color=color, lw=1, alpha=.45)
        ax.plot([], [], color=color, lw=2, label=label)
    ax.axvline(1.067, color="black", ls="--", lw=1)
    ax.text(1.15, 8, "1.067 µM", rotation=90, fontsize=8)
    ax.set_xscale("log")
    ax.set_ylim(-25, 110)
    ax.set_xlabel("Salbutamol concentration (µM, log scale)")
    ax.set_ylabel("NCATS Ratio response (normalized cAMP assay)")
    ax.set_title("ADRB2 agonism: raw replicates and independent baseline-fixed fits")
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "adrb2_qhts_curves.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    asm_figure()
    qhts_figure()
    print("Wrote", FIG / "asm_evidence.png")
    print("Wrote", FIG / "adrb2_qhts_curves.png")
