#!/usr/bin/env python3
"""Compact benchmark figure for the A4 technical report."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "reward-v2-results.json"
OUT = ROOT / "docs" / "assets" / "benchmark-v2-report"

LABELS = {
    "01-ipf-tnik-rentosertib": "01  IPF · TNIK · rentosertib",
    "02-psoriasis-tyk2-deucravacitinib": "02  Psoriasis · TYK2 · deucravacitinib",
    "03-covid-aak1-baricitinib": "03  COVID · AAK1 · baricitinib",
    "04-breast-prmt5-pemrametostat": "04  Breast · PRMT5 · pemrametostat",
    "05-asthma-il4r-dupilumab": "05  Asthma · IL4R · dupilumab",
    "06-alzheimer-gls-crizotinib": "06  Alzheimer · GLS · crizotinib",
    "07-osteoarthritis-ctss-riluzole": "07  Osteoarthritis · CTSS · riluzole",
    "08-alzheimer-tyk2-deucravacitinib": "08  Alzheimer · TYK2 · deucravacitinib",
    "09-mesothelioma-bub1-bay1816032": "09  Mesothelioma · BUB1 · BAY-1816032",
    "10-covid-parp1-cvl218": "10  COVID · PARP1 · CVL218",
}
TYPE_COLORS = {
    "clinical_established": "#3B6EA8",
    "clinical_signal": "#2A9D8F",
    "preclinical_established": "#7FA650",
    "negative": "#D97757",
    "exploratory": "#7A7F87",
}
TYPE_LABELS = {
    "clinical_established": "clinical established",
    "clinical_signal": "clinical signal",
    "preclinical_established": "preclinical established",
    "negative": "negative",
    "exploratory": "exploratory",
}


def main() -> None:
    rows = sorted(json.loads(DATA.read_text())["rows"], key=lambda r: r["reward"], reverse=True)
    n = len(rows)
    ys = list(range(n))
    fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=300)
    fig.subplots_adjust(left=0.33, right=0.88, top=0.80, bottom=0.31)
    ax.axvspan(0.80, 1.18, color="#E9F4EC", alpha=0.9, zorder=0)
    ax.axvline(0.60, color="#9A7B4F", linestyle=(0, (3, 3)), linewidth=0.9, zorder=1)
    ax.axvline(0.80, color="#2F7D4F", linestyle=(0, (5, 3)), linewidth=1.0, zorder=1)
    colors = [TYPE_COLORS.get(r["task_type"], "#7A7F87") for r in rows]
    bars = ax.barh(ys, [r["reward"] for r in rows], height=0.62, color=colors, edgecolor="white", linewidth=0.7, zorder=3)
    for y, r in zip(ys, rows):
        legacy = float(r["legacy_reward"])
        ax.plot([legacy, legacy], [y - 0.29, y + 0.29], color="#262626", linewidth=1.0, alpha=0.72, zorder=4)
    for y, r in zip(ys, rows):
        value = float(r["reward"])
        if r["calibrated_negative_success"]:
            ax.scatter([value + 0.014], [y], s=24, color="#111111", edgecolor="white", linewidth=0.6, zorder=6, clip_on=False)
        ax.text(1.17, y, f"{value:.3f}", va="center", ha="right", fontsize=7.8, color="#1F2933", fontweight="bold", zorder=7)
    ax.set_yticks(ys)
    ax.set_yticklabels([LABELS.get(r["task_id"], r["task_id"]) for r in rows], fontsize=7.4, color="#20262E")
    ax.invert_yaxis()
    ax.set_xlim(0, 1.18)
    ax.set_ylim(n - 0.45, -0.55)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Reward v2  (0–1)", fontsize=8.4, color="#333A42", labelpad=5)
    ax.grid(axis="x", color="#E3E7EB", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#B8C0C8")
    ax.spines["bottom"].set_color("#B8C0C8")
    ax.tick_params(axis="both", colors="#333A42", length=0)

    fig.text(0.045, 0.945, "Frontier Life Science 1.0", fontsize=16, fontweight="bold", color="#17202A")
    fig.text(0.045, 0.905, "codex + step-5  ·  reward v2  ·  10 existing trajectories", fontsize=8.4, color="#55606B")
    fig.text(0.965, 0.945, "mean 0.803", ha="right", va="top", fontsize=13, fontweight="bold", color="#17202A")
    fig.text(0.965, 0.905, "positive 0/10  ·  calibrated negative 6/10", ha="right", va="top", fontsize=7.6, color="#55606B")

    handles = [Patch(facecolor=TYPE_COLORS[t], edgecolor="white", label=TYPE_LABELS[t]) for t in TYPE_COLORS]
    handles += [
        Line2D([0], [0], color="#262626", lw=1.0, label="legacy score"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#111111", markeredgecolor="white", markersize=4, label="calibrated negative"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.105), ncol=3, frameon=False, fontsize=6.6,
               handlelength=1.0, columnspacing=1.0, labelspacing=0.7)
    fig.text(0.045, 0.018,
             "Gray tick = legacy score; dot = calibrated negative. Dashed lines: 0.60 floor, 0.80 positive threshold. No positive successes.",
             fontsize=6.2, color="#6B747D")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT.with_suffix(f".{ext}"), dpi=300, facecolor="white")
    print(f"wrote {OUT.with_suffix('.png')}")


if __name__ == "__main__":
    main()
