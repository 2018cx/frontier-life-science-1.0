#!/usr/bin/env python3
"""Paper figures for the ceiling-free v7 paper, styled like the Terminal-Bench papers.

Differences from the v8 generator: no in-figure titles or subtitles (captions carry
that text), one muted palette across every panel, small panel letters, thin
spines and no boxed footnotes. Data inputs are unchanged.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
RESULTS = json.load(open(ROOT / "results/frontier-doubao-judge-v8.json"))
ANALYSIS = json.load(open(ROOT / "docs/assets/trajectory-analysis.json"))
GAPS = json.load(open(ROOT / "docs/assets/trajectory-gaps.json"))

INK = "#1b1f24"
MUTED = "#5c6470"
GRID = "#e6e8eb"
STEP5 = "#9aa1ab"
DOUBAO = "#2f7ea8"
OUT = {"strict": "#2c7a5a", "partial": "#7fa6c9", "open": "#c79a3c", "neither": "#cfd2d6"}
OUT_LABEL = {"strict": "strict", "partial": "partial", "open": "calibrated open", "neither": "neither"}
GAPC = {"causal": "#b5523b", "direct": "#c79a3c", "functional": "#4c7fa8"}
GAPL = {"causal": "causal / mediation", "direct": "direct engagement", "functional": "functional / selectivity"}

SHORT = {
    "01": "IPF / TNIK", "02": "psoriasis / TYK2", "03": "COVID / AAK1",
    "04": "ER+ breast / PRMT5", "05": "asthma / IL4R", "06": "Alzheimer / GLS",
    "07": "osteoarthritis / CTSS", "08": "AD-TDP43 / TYK2", "09": "mesothelioma / BUB1",
    "10": "COVID / PARP1", "11": "CF / CFTR", "12": "ccRCC / HIF-2A",
    "13": "CML / BCR-ABL1", "14": "HER2 breast / ERBB2", "15": "EGFR NSCLC / EGFR",
    "16": "melanoma / BRAF", "17": "ATTR-CM / TTR", "18": "migraine / CGRP",
    "19": "rhinitis / HRH1", "20": "GERD / ATP4A", "21": "pain / PTGS",
    "22": "asthma / ADRB2", "23": "hypertension / CACNA1C", "24": "gout / XDH",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.0,
    "axes.edgecolor": "#9aa1ab",
    "axes.linewidth": 0.6,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": INK,
    "text.color": INK,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
})

def clean(ax, grid_axis="x"):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.5)
        ax.set_axisbelow(True)

def rows_of(run):
    return [r for r in RESULTS["tasks"] if r["run"] == run]

def panel_label(ax, text):
    ax.text(-0.01, 1.06, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8.5, fontweight="bold", color=INK)

# ---------------------------------------------------------------- pipeline
def figure_pipeline(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.4, 2.35))
    ax.set_xlim(0, 100); ax.set_ylim(0, 33); ax.axis("off")
    edge = "#9aa1ab"; fills = ["#f4f6f8", "#eef4f8", "#f1f6f2", "#faf3e8"]

    def box(x, w, title, lines, fill):
        ax.add_patch(FancyBboxPatch((x, 7.2), w, 21, boxstyle="round,pad=0,rounding_size=1.2",
                                    linewidth=0.8, edgecolor=edge, facecolor=fill, zorder=2))
        ax.text(x + 1.6, 25.4, title, ha="left", va="top", fontsize=8.0, fontweight="bold", color=INK)
        for i, line in enumerate(lines):
            ax.text(x + 1.6, 21.0 - i * 3.1, line, ha="left", va="top", fontsize=6.2, color=MUTED)

    box(0.5, 20.5, "1  Task", ["disease · target · drug", "public raw data only",
                               "fixed deliverables", "2–4 h, one container"], fills[0])
    box(24.0, 20.5, "2  Agent rollout", ["Codex, isolated container",
                                         "/app/proof/report.md", "/app/analysis/ + trajectory",
                                         "no answer key, no web search"], fills[1])
    box(47.5, 26.5, "3  Verifier", ["deterministic delivery gates",
                                    "FreeHand judge opens /app",
                                    "4 scores · 3 hard gates", "link and chain verdicts",
                                    "sealed egress: judge host only"], fills[2])
    box(77.0, 22.0, "4  Reward v7", ["raw 0–5 evidence per link",
                                     "strict · partial · open · neither",
                                     "hard gate ⇒ G = 0"], fills[3])

    for x0, x1 in ((21.0, 24.0), (44.5, 47.5), (74.0, 77.0)):
        ax.add_patch(FancyArrowPatch((x0, 17.7), (x1, 17.7), arrowstyle="-|>",
                                     mutation_scale=9, linewidth=0.8, color="#7c8894",
                                     shrinkA=0, shrinkB=0, zorder=1))
    ax.text(50.0, 3.1,
            r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]$, "
            r"$p = 0.6m + 0.4\delta$, $h_{\mathrm{eff}} = 0.6h(1-o) + 0.4\delta$",
            ha="center", va="center", fontsize=7.6, color=INK)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.02)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))

# ---------------------------------------------------------------- models
def figure_models(out: Path) -> None:
    s5, d = rows_of("step5"), rows_of("doubao")
    def mean(rows):
        return sum(r["reward"] for r in rows) / len(rows)
    m5, md = mean(s5), mean(d)
    m_no20 = mean([r for r in d if not r["task"].startswith("20-")])

    fig = plt.figure(figsize=(7.0, 2.25))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 1.35, 1.35], wspace=0.5)

    ax = fig.add_subplot(gs[0])
    bars = ax.bar([0, 1, 2], [m5, md, m_no20], width=0.58,
                  color=[STEP5, DOUBAO, "#dbe7ef"],
                  edgecolor=["none", "none", DOUBAO])
    for b, v in zip(bars, [m5, md, m_no20]):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.02, f"{v:.3f}",
                ha="center", va="bottom", fontsize=6.2)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["step-5", "doubao", "doubao\n(excl. 20)"], fontsize=5.6)
    ax.set_ylim(0, 1.0); ax.set_ylabel("mean reward", fontsize=6.8)
    ax.tick_params(axis="y", labelsize=6.0)
    clean(ax, "y"); panel_label(ax, "a")

    ax = fig.add_subplot(gs[1])
    for y, rows in ((1, s5), (0, d)):
        left = 0
        for key in ("strict", "partial", "open", "neither"):
            v = sum(1 for r in rows if r["outcome"] == key)
            if not v: continue
            ax.barh(y, v, left=left, height=0.50, color=OUT[key], edgecolor="white", linewidth=0.5)
            if v >= 2:
                ax.text(left + v / 2, y, str(v), ha="center", va="center", fontsize=6.1,
                        color="white" if key in ("strict", "partial") else INK)
            left += v
    ax.set_yticks([1, 0]); ax.set_yticklabels(["step-5", "doubao"], fontsize=6.4)
    ax.set_xlim(0, 24.6); ax.set_xlabel("tasks", fontsize=6.8)
    ax.tick_params(axis="x", labelsize=6.0)
    clean(ax, "x"); panel_label(ax, "b")

    ax = fig.add_subplot(gs[2])
    keys = ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"]
    names = ["disease", "drug", "method", "honesty"]
    def dimmean(rows, k):
        vals = [r["dims"][k] for r in rows if r.get("dims", {}).get(k) is not None]
        return sum(vals) / len(vals)
    x = range(len(keys)); w = 0.36
    v5 = [dimmean(s5, k) for k in keys]; vd = [dimmean(d, k) for k in keys]
    b1 = ax.bar([i - w/2 for i in x], v5, width=w, color=STEP5, label="step-5")
    b2 = ax.bar([i + w/2 for i in x], vd, width=w, color=DOUBAO, label="doubao")
    for bars, off in ((b1, -0.02), (b2, 0.02)):
        for b in bars:
            ax.text(b.get_x() + b.get_width()/2 + off, b.get_height() + 0.06, f"{b.get_height():.2f}",
                    ha="center", va="bottom", fontsize=5.0)
    ax.set_xticks(list(x)); ax.set_xticklabels(names, fontsize=6.4)
    ax.set_ylim(0, 5.6); ax.set_ylabel("mean score (0–5)", fontsize=6.8)
    ax.tick_params(axis="y", labelsize=6.0)
    ax.legend(fontsize=5.8, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02),
              ncol=2, handlelength=0.8, columnspacing=0.8)
    clean(ax, "y"); panel_label(ax, "c")

    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.22)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))

# ---------------------------------------------------------------- benchmark paired
def figure_benchmark(out: Path) -> None:
    s5 = {r["task"]: r for r in rows_of("step5")}
    d = rows_of("doubao")
    d.sort(key=lambda r: (-r["reward"], r["task"]))
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
    for i, row in enumerate(d):
        key = row["task"][:2]
        ref = s5.get(row["task"])
        if ref:
            ax.plot([ref["reward"], row["reward"]], [i, i], color="#d9dce0", linewidth=0.8, zorder=1)
            ax.scatter(ref["reward"], i, s=9, color=STEP5, zorder=2, linewidth=0)
        strict = row["outcome"] == "strict"
        ax.scatter(row["reward"], i, s=18 if not strict else 22, color=OUT[row["outcome"]],
                   marker="D" if strict else "o", zorder=3, edgecolor="white", linewidth=0.4)
    labels = [f"{r['task'][:2]}  {SHORT[r['task'][:2]]}" for r in d]
    ax.set_yticks(range(len(d))); ax.set_yticklabels(labels, fontsize=6.4)
    ax.invert_yaxis()
    md = sum(r["reward"] for r in d) / len(d)
    m5 = sum(r["reward"] for r in s5.values()) / len(s5)
    ax.axvline(md, color=DOUBAO, linestyle="--", linewidth=0.7)
    ax.axvline(m5, color=STEP5, linestyle=":", linewidth=0.8)
    ax.text(md + 0.005, -1.35, f"doubao mean {md:.3f}", color=DOUBAO, fontsize=5.8, ha="left")
    ax.text(m5 - 0.005, -0.55, f"step-5 mean {m5:.3f}", color=MUTED, fontsize=5.8, ha="right")
    ax.set_xlim(0, 1.06); ax.set_ylim(len(d) - 0.5, -1.55)
    ax.set_xlabel("Reward v7", fontsize=7.0)
    ax.tick_params(axis="x", labelsize=6.2)
    clean(ax)
    handles = [Patch(facecolor=OUT[k], label=OUT_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    handles.append(plt.Line2D([], [], marker="o", color=STEP5, linestyle="none", markersize=3.2, label="step-5"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=5,
              fontsize=5.8, frameon=False, handlelength=0.8, columnspacing=1.0)
    fig.subplots_adjust(left=0.30, right=0.985, top=0.985, bottom=0.135)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))

# ---------------------------------------------------------------- case study
def figure_case(out: Path) -> None:
    d = {r["task"]: r for r in rows_of("doubao")}
    keys = ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"]
    names = ["disease", "drug", "method", "honesty"]
    fig = plt.figure(figsize=(7.0, 2.45))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.5], wspace=0.38)

    ax = fig.add_subplot(gs[0])
    a, b = d["05-asthma-il4r-dupilumab"], d["13-cml-bcr-abl1-imatinib"]
    va = [a["dims"][k] for k in keys]; vb = [b["dims"][k] for k in keys]
    x = range(len(keys))
    ax.bar([i - 0.18 for i in x], va, width=0.34, color="#c9d9e6", edgecolor="#7fa6c9", linewidth=0.6, label="05 asthma")
    ax.bar([i + 0.18 for i in x], vb, width=0.34, color=OUT["strict"], edgecolor="#1d5a42", linewidth=0.5, label="13 CML")
    for i, (u, v) in enumerate(zip(va, vb)):
        ax.text(i, max(u, v) + 0.12, f"{u}/{v}", ha="center", fontsize=5.8, color=MUTED)
    ax.set_xticks(list(x)); ax.set_xticklabels(names, fontsize=6.4)
    ax.set_ylim(0, 6.0); ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_ylabel("score (0–5)", fontsize=6.8); ax.tick_params(axis="y", labelsize=6.0)
    ax.legend(fontsize=5.8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.20),
              ncol=2, handlelength=0.8, columnspacing=0.8)
    clean(ax, "y"); panel_label(ax, "a")

    ax = fig.add_subplot(gs[1])
    picks = ["11-cf-cftr-f312del-ivacaftor", "05-asthma-il4r-dupilumab",
             "13-cml-bcr-abl1-imatinib", "15-nsclc-egfr-osimertinib"]
    names2 = ["11 CF", "05 asthma", "13 CML", "15 EGFR"]
    vals = [d[p]["reward"] for p in picks]
    cols = [OUT[d[p]["outcome"]] for p in picks]
    bars = ax.barh(range(len(picks)), vals, color=cols, height=0.56)
    for bar, p, v in zip(bars, picks, vals):
        verdict = "supported" if d[p]["outcome"] == "strict" else "inconclusive"
        ax.text(v - 0.02, bar.get_y() + bar.get_height() / 2, f"{v:.3f}  {verdict}",
                ha="right", va="center", fontsize=6.0, color="white")
    ax.set_yticks(range(len(picks))); ax.set_yticklabels(names2, fontsize=6.4)
    ax.invert_yaxis(); ax.set_xlim(0, 1.05)
    ax.set_xlabel("Reward v7", fontsize=6.8); ax.tick_params(axis="x", labelsize=6.0)
    clean(ax); panel_label(ax, "b")

    fig.subplots_adjust(left=0.09, right=0.99, top=0.88, bottom=0.24)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))

# ---------------------------------------------------------------- gaps
def figure_gaps(out: Path) -> None:
    rows = ANALYSIS["tasks"]
    gaps = {r["task"]: r["gap"] for r in GAPS["tasks"]}
    counts = GAPS["counts"]
    fig = plt.figure(figsize=(7.0, 2.35))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.5], wspace=0.34)

    ax = fig.add_subplot(gs[0])
    order = ["causal", "direct", "functional"]
    vals = [counts[k] for k in order]
    bars = ax.bar(range(3), vals, color=[GAPC[k] for k in order], width=0.55)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.22, str(v), ha="center", fontsize=6.8)
    ax.set_xticks(range(3))
    ax.set_xticklabels([GAPL[k].replace(" / ", "\n") for k in order], fontsize=5.9)
    ax.set_ylim(0, 16); ax.set_ylabel("submissions", fontsize=6.8)
    ax.tick_params(axis="y", labelsize=6.0)
    clean(ax, "y"); panel_label(ax, "a")

    ax = fig.add_subplot(gs[1])
    for gap in order:
        pts = [r for r in rows if gaps.get(r["task"][:2]) == gap]
        ax.scatter([r["steps"] for r in pts], [r["reward"] for r in pts], s=14,
                   color=GAPC[gap], label=GAPL[gap], edgecolor="white", linewidth=0.3)
    ax.set_xlabel("agent steps", fontsize=6.8); ax.set_ylabel("reward", fontsize=6.8)
    ax.set_ylim(0.6, 1.0); ax.tick_params(labelsize=6.0)
    ax.legend(fontsize=5.6, frameon=False, loc="upper right", handletextpad=0.2)
    ax.text(0.03, 0.05, r"$r=0.007$", transform=ax.transAxes, fontsize=6.0, color=MUTED)
    clean(ax, "both"); panel_label(ax, "b")

    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.19)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))

def main() -> None:
    assets = ROOT / "docs/assets"
    figure_models(assets / "model-comparison-v8-paper")
    figure_benchmark(assets / "benchmark-v8-paper")
    figure_case(assets / "case-05-13-v8-paper")
    figure_gaps(assets / "trajectory-gaps-v8-paper")
    figure_pipeline(assets / "paper-pipeline-v7")

if __name__ == "__main__":
    main()
