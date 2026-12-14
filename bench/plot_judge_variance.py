#!/usr/bin/env python3
"""Figure: single-sample vs 3-sample judging under the ceiling-free reward."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "results/frontier-v7x3.json").read_text())
OUT = ROOT / "docs/assets/judge-variance-v1"

COLORS = {
    "strict": "#1b6b45",
    "partial": "#5b7fa6",
    "open": "#b7c9d9",
    "neither": "#c2503a",
}
LABELS = {
    "strict": "strict",
    "partial": "partial",
    "open": "open",
    "neither": "neither",
}
ORDER = ["strict", "partial", "open", "neither"]


def main() -> None:
    rows = [r for r in DATA["tasks"] if r["run"] == "step5"]
    old_counts = {k: sum(r["old_outcome"] == k for r in rows) for k in ORDER}
    new_counts = {k: sum(r["outcome"] == k for r in rows) for k in ORDER}

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(6.6, 3.2), dpi=320,
        gridspec_kw={"width_ratios": [1.45, 1.0], "wspace": 0.38},
    )
    for r in rows:
        ax.plot([r["old_reward"], r["reward"]], [r["old_reward"], r["reward"]],
                color="#cfcfcf", lw=0.7, zorder=1)
        ax.scatter(r["old_reward"], r["reward"], s=24,
                   color=COLORS[r["outcome"]], edgecolor="white", linewidth=0.45, zorder=3)
    lo = min(min(r["old_reward"], r["reward"]) for r in rows) - 0.03
    hi = max(max(r["old_reward"], r["reward"]) for r in rows) + 0.03
    ax.plot([lo, hi], [lo, hi], color="#555555", lw=0.7, ls="--", zorder=2)
    for key in ("05", "13", "11"):
        r = next(x for x in rows if x["task"].startswith(key))
        ax.annotate(
            f"{key}",
            (r["old_reward"], r["reward"]),
            xytext=(4, -7), textcoords="offset points",
            fontsize=5.5, color="#1f1f1f",
        )
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("single-sample reward (old v6)", fontsize=6.4)
    ax.set_ylabel("3-sample reward (v7, ceiling-free)", fontsize=6.4)
    ax.set_title("A  judge sampling moves the score", loc="left", fontsize=7.6)
    ax.grid(color="#ececec", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=5.9, length=2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    n = len(rows)
    y = np.arange(2)
    for i, counts in enumerate((old_counts, new_counts)):
        left = 0.0
        for key in ORDER:
            share = counts[key] / n
            bx.barh(i, share, left=left, height=0.52, color=COLORS[key],
                    edgecolor="white", linewidth=0.7)
            if share >= 0.08:
                bx.text(left + share / 2, i, str(counts[key]), ha="center", va="center",
                        fontsize=5.8, color="white" if key in ("strict", "partial", "neither") else "#27445a")
            left += share
    bx.set_yticks(y)
    bx.set_yticklabels(["old\n1 sample", "new\n3 samples"], fontsize=6.0)
    bx.set_xlim(0, 1)
    bx.set_ylim(1.55, -0.55)
    bx.set_xticks([0, 0.5, 1.0])
    bx.set_xticklabels(["0", "50", "100%"], fontsize=5.8)
    bx.set_title("B  outcome mix, 23 tasks", loc="left", fontsize=7.6, pad=10)
    bx.tick_params(length=0)
    for side in ("top", "right", "left"):
        bx.spines[side].set_visible(False)
    handles = [Patch(facecolor=COLORS[k], label=LABELS[k]) for k in ORDER]
    bx.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.22),
              ncol=4, fontsize=4.9, frameon=False, handlelength=0.8,
              columnspacing=0.7, handletextpad=0.3)

    fig.text(0.008, 0.965,
             "single-sample strictness is not robust: the only strict task disappears under 3 samples",
             fontsize=8.1, color="#1f1f1f", fontweight="bold")
    fig.text(0.008, 0.018,
             "Old = published v6 with per-task ceilings, one judge sample. New = v7 ceiling-free, three samples,\n"
             "min-per-dimension aggregation. Strict = full-chain supported and positive-success floors met.",
             fontsize=4.9, color="#5b5b5b", linespacing=1.35)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.855, bottom=0.20)
    fig.savefig(OUT.with_suffix(".pdf"))
    fig.savefig(OUT.with_suffix(".png"))
    print(f"wrote {OUT.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
