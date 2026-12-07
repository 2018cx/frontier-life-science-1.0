#!/usr/bin/env python3
"""Publication-style benchmark chart for reward v2.

Reads docs/reward-v2-results.json, writes docs/assets/benchmark-v2.{png,pdf,svg}.
"""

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
OUT = ROOT / "docs" / "assets" / "benchmark-v2"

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
    payload = json.loads(DATA.read_text(encoding="utf-8"))
    rows = sorted(payload["rows"], key=lambda r: r["reward"], reverse=True)
    n = len(rows)
    ys = list(range(n))

    fig, ax = plt.subplots(figsize=(13.2, 7.6), dpi=300)
    fig.subplots_adjust(left=0.34, right=0.965, top=0.80, bottom=0.22)

    # success / calibrated bands
    ax.axvspan(0.80, 1.02, color="#E9F4EC", alpha=0.9, zorder=0)
    ax.axvline(0.60, color="#9A7B4F", linestyle=(0, (3, 3)), linewidth=1.0, zorder=1)
    ax.axvline(0.80, color="#2F7D4F", linestyle=(0, (5, 3)), linewidth=1.2, zorder=1)

    colors = [TYPE_COLORS.get(r["task_type"], "#7A7F87") for r in rows]
    bars = ax.barh(ys, [r["reward"] for r in rows], height=0.62, color=colors, edgecolor="white", linewidth=0.8, zorder=3)

    # legacy ticks
    for y, r in zip(ys, rows):
        legacy = float(r["legacy_reward"])
        ax.plot([legacy, legacy], [y - 0.30, y + 0.30], color="#262626", linewidth=1.2, alpha=0.72, zorder=4)

    # value labels + calibrated markers
    for y, r, bar in zip(ys, rows, bars):
        value = float(r["reward"])
        calibrated = bool(r["calibrated_negative_success"])
        if calibrated:
            ax.scatter(
                [value + 0.018],
                [y],
                s=34,
                color="#111111",
                edgecolor="white",
                linewidth=0.7,
                zorder=6,
                clip_on=False,
            )
        ax.text(
            1.02,
            y,
            f"{value:.3f}",
            va="center",
            ha="right",
            fontsize=9.8,
            color="#1F2933",
            fontweight="bold",
            zorder=7,
        )

    ax.set_yticks(ys)
    ax.set_yticklabels([LABELS.get(r["task_id"], r["task_id"]) for r in rows], fontsize=9.6, color="#20262E")
    ax.invert_yaxis()
    ax.set_xlim(0, 1.06)
    ax.set_ylim(n - 0.45, -0.55)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Reward v2  (0–1)", fontsize=10.5, color="#333A42", labelpad=8)
    ax.grid(axis="x", color="#E3E7EB", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#B8C0C8")
    ax.spines["bottom"].set_color("#B8C0C8")
    ax.tick_params(axis="both", colors="#333A42", length=0)

    # threshold labels
    ax.text(0.60, -0.49, "0.60 calibrated floor", ha="center", va="bottom", fontsize=8.2, color="#7A5C36")
    ax.text(0.80, -0.49, "0.80 positive threshold", ha="center", va="bottom", fontsize=8.2, color="#2F6B45")

    # header
    fig.text(0.045, 0.935, "Frontier Life Science 1.0", fontsize=22, fontweight="bold", color="#17202A")
    fig.text(
        0.045,
        0.895,
        "codex + step-5  ·  reward v2  ·  10 existing trajectories",
        fontsize=11.2,
        color="#55606B",
    )
    fig.text(
        0.965,
        0.935,
        "mean 0.803",
        ha="right",
        va="top",
        fontsize=18,
        fontweight="bold",
        color="#17202A",
    )
    fig.text(
        0.965,
        0.895,
        "positive 0/10  ·  calibrated negative 6/10",
        ha="right",
        va="top",
        fontsize=10.2,
        color="#55606B",
    )

    # legend
    handles = [Patch(facecolor=TYPE_COLORS[t], edgecolor="white", label=TYPE_LABELS[t]) for t in TYPE_COLORS]
    handles += [
        Line2D([0], [0], color="#262626", lw=1.2, label="legacy score"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#111111", markeredgecolor="white", markersize=5, label="calibrated negative"),
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.075),
        ncol=4,
        frameon=False,
        fontsize=8.6,
        handlelength=1.2,
        columnspacing=1.4,
    )

    fig.text(
        0.045,
        0.025,
        "Bars sorted by v2 reward. Gray tick = old four-dimension weighted score; dot = calibrated negative. No task reached positive success.",
        fontsize=8.0,
        color="#6B747D",
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT.with_suffix(f".{ext}"), dpi=300, facecolor="white")
    print(f"wrote {OUT.with_suffix('.png')}")
    print(f"wrote {OUT.with_suffix('.pdf')}")
    print(f"wrote {OUT.with_suffix('.svg')}")


if __name__ == "__main__":
    main()
