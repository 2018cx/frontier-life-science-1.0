#!/usr/bin/env python3
"""Figure 1 (v7): link-wise scoring with a strict endpoint.

The positive-success branch is split into strict full-chain and two-link
partial success so the primary endpoint is visible in the workflow itself.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "docs" / "assets" / "paper-pipeline-v7"

INK = "#1F2933"
MUTED = "#5B6670"
ARROW = "#7C8894"

TASK_EDGE, TASK_FILL = "#8A94A0", "#F4F6F8"
DT_EDGE, DT_FILL = "#3B6EA5", "#E9F1F9"
TD_EDGE, TD_FILL = "#3F7F6B", "#E9F3EF"
CHECK_EDGE, CHECK_FILL = "#5B6670", "#F4F5F7"
STRICT_EDGE, STRICT_FILL = "#2F6B4F", "#E8F2EC"
PART_EDGE, PART_FILL = "#3B6EA5", "#E9F1F9"
OPEN_EDGE, OPEN_FILL = "#6B5B95", "#F1EEF8"


def box(ax, x, y, w, h, title, lines, edge, fill, body_size=6.0, title_size=8.0):
    ax.add_patch(
        FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.0,rounding_size=0.8",
            linewidth=1.1, edgecolor=edge, facecolor=fill, zorder=2,
        )
    )
    ax.text(x + 1.2, y + h - 1.4, title, ha="left", va="top",
            fontsize=title_size, fontweight="bold", color=INK, zorder=3)
    for i, line in enumerate(lines):
        ax.text(x + 1.2, y + h - 4.6 - i * 3.0, line, ha="left", va="top",
                fontsize=body_size, color=MUTED, linespacing=1.15, zorder=3)


def arrow(ax, p0, p1):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=10,
                                 linewidth=1.1, color=ARROW, shrinkA=0, shrinkB=0, zorder=1))


def main() -> None:
    fig, ax = plt.subplots(figsize=(7.6, 3.7))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 48)
    ax.axis("off")

    ax.text(50, 45.6,
            r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]$"
            r"    with $G=0$ on a hard gate",
            ha="center", va="center", fontsize=8.0, color=INK)

    box(ax, 1.0, 9.0, 18.0, 28.0, "Task + sandbox",
        ["disease–target–drug", "public raw data only", "fixed report + code", "2 h, one container"],
        TASK_EDGE, TASK_FILL, body_size=6.2)
    box(ax, 25.5, 26.0, 26.5, 15.0, "Disease → target",
        ["evidence level 0–5", r"own ceiling $c_d$", "raw score retained"],
        DT_EDGE, DT_FILL, body_size=6.3)
    box(ax, 25.5, 4.5, 26.5, 15.0, "Target → drug",
        ["evidence level 0–5", r"own ceiling $c_g$", "raw score retained"],
        TD_EDGE, TD_FILL, body_size=6.3)
    box(ax, 57.5, 3.5, 18.0, 38.5, "Quality checks",
        ["report + code", "method ≥ 3", "honesty ≥ 3", "hard gates clear"],
        CHECK_EDGE, CHECK_FILL, body_size=6.2)

    box(ax, 79.0, 30.5, 20.5, 11.0, "Strict full chain",
        ["full chain supported", "both links ≥3; one ≥4"],
        STRICT_EDGE, STRICT_FILL, body_size=5.8, title_size=7.8)
    box(ax, 79.0, 17.0, 20.5, 11.0, "Two-link partial",
        ["full chain inconclusive", "both links ≥3; one ≥4"],
        PART_EDGE, PART_FILL, body_size=5.8, title_size=7.8)
    box(ax, 79.0, 3.5, 20.5, 11.0, "Calibrated-open",
        ["weakest link <3", "full chain inconclusive"],
        OPEN_EDGE, OPEN_FILL, body_size=5.8, title_size=7.8)
    ax.text(89.2, 1.2, "Neither: valid delivery, no success class",
            ha="center", va="center", fontsize=5.6, color=MUTED, style="italic")

    arrow(ax, (19.0, 23.0), (23.0, 23.0))
    ax.plot([23.0, 23.0], [12.0, 33.5], color=ARROW, linewidth=1.1, zorder=1)
    arrow(ax, (23.0, 33.5), (25.5, 33.5))
    arrow(ax, (23.0, 12.0), (25.5, 12.0))
    arrow(ax, (52.0, 33.5), (57.5, 33.5))
    arrow(ax, (52.0, 12.0), (57.5, 12.0))

    # Checks branch into the three reported outcomes.
    ax.plot([75.5, 77.3], [33.5, 33.5], color=ARROW, linewidth=1.1, zorder=1)
    ax.plot([77.3, 77.3], [8.8, 36.0], color=ARROW, linewidth=1.1, zorder=1)
    arrow(ax, (77.3, 36.0), (79.0, 36.0))
    arrow(ax, (77.3, 22.5), (79.0, 22.5))
    arrow(ax, (77.3, 8.8), (79.0, 8.8))

    fig.savefig(f"{OUT}.pdf", facecolor="white", bbox_inches="tight",
                pad_inches=0.02, metadata={"CreationDate": None})
    fig.savefig(f"{OUT}.png", dpi=320, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    print(f"wrote {OUT}.pdf and .png")


if __name__ == "__main__":
    main()
