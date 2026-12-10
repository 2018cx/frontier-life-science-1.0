#!/usr/bin/env python3
"""Figure 1 of the paper: the task and reward-v6 workflow.

Six stages in two rows, left to right then right to left, so each box is wide
enough for its text at print size.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "docs" / "assets" / "paper-pipeline-v6"

INK = "#1F2933"
MUTED = "#5B6670"
FILL = ["#EDF1F5", "#E7F0EC", "#E7F0EC", "#F5EEE4", "#EDE9F2", "#E9EDF6"]
EDGE = ["#9BA7B4", "#5E8F7C", "#5E8F7C", "#B0813F", "#7A6C9A", "#4A6591"]

STAGES = [
    ("1  Task", "disease – target – drug\nno expected verdict\nno mechanism recipe"),
    ("2  Sandbox", "public raw data only\nanswer use is audited\n2 h budget, one container"),
    ("3  Two chains", "disease → target: own ceiling\ntarget → drug: own ceiling\nopen links may be inconclusive"),
    ("6  Reward v6", "0.40·DT + 0.35·TD\n+ 0.15·method + 0.10·honesty\nmethod < 3 cannot establish"),
    ("5  Verifier", "fixed report + code\nthree hard gates\nper-link and full-chain verdicts"),
    ("4  Deliverables", "proof/report.md\nanalysis/ with the code\nfor every number"),
]

W, H = 0.30, 0.33
ROW_Y = [0.56, 0.07]
COL_X = [0.02, 0.35, 0.68]


def box(ax, x, y, title, body, i):
    ax.add_patch(FancyBboxPatch((x, y), W, H, boxstyle="round,pad=0.010,rounding_size=0.018",
                                linewidth=1.3, edgecolor=EDGE[i], facecolor=FILL[i], zorder=2))
    ax.text(x + 0.014, y + H - 0.045, title, ha="left", va="top", fontsize=11.0,
            fontweight="bold", color=INK, zorder=3)
    ax.text(x + 0.014, y + H - 0.115, body, ha="left", va="top", fontsize=8.8,
            color=MUTED, linespacing=1.55, zorder=3)


def arrow(ax, p0, p1):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=14,
                                 linewidth=1.4, color="#7C8894", shrinkA=3, shrinkB=3, zorder=1))


def main() -> None:
    fig, ax = plt.subplots(figsize=(9.6, 4.3), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    for i, (title, body) in enumerate(STAGES):
        row, col = divmod(i, 3)
        box(ax, COL_X[col], ROW_Y[row], title, body, i)

    for col in range(2):
        y = ROW_Y[0] + H / 2
        arrow(ax, (COL_X[col] + W + 0.004, y), (COL_X[col + 1] - 0.004, y))
    # row 2 runs right to left: deliverables -> verifier -> reward
    for col in range(2):
        y = ROW_Y[1] + H / 2
        arrow(ax, (COL_X[col + 1] - 0.004, y), (COL_X[col] + W + 0.004, y))

    # turn the corner: stage 3 -> stage 4 (right edge, row 1 to row 2)
    x_turn = COL_X[2] + W / 2
    arrow(ax, (x_turn, ROW_Y[0] - 0.006), (x_turn, ROW_Y[1] + H + 0.006))

    fig.savefig(f"{OUT}.png", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(f"{OUT}.pdf", facecolor="white", bbox_inches="tight", pad_inches=0.04)
    print(f"wrote {OUT}.png")


if __name__ == "__main__":
    main()
