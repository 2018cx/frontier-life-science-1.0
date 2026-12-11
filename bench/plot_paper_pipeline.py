#!/usr/bin/env python3
"""Figure 1 of the paper: the link-wise scoring workflow.

Left-to-right layout with two parallel evidence lanes. The lanes keep their
independent ceilings, join at the delivery/method/honesty checks, and then
split into the positive and calibrated-open outcomes. Vector PDF is the
primary output; the PNG is kept for the README and Hugging Face card.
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
ARROW = "#7C8894"

TASK_EDGE, TASK_FILL = "#8A94A0", "#F4F6F8"
DT_EDGE, DT_FILL = "#3B6EA5", "#E9F1F9"
TD_EDGE, TD_FILL = "#3F7F6B", "#E9F3EF"
CHECK_EDGE, CHECK_FILL = "#5B6670", "#F4F5F7"
POS_EDGE, POS_FILL = "#B0792A", "#FBF2E4"
OPEN_EDGE, OPEN_FILL = "#6B5B95", "#F1EEF8"


def box(ax, x, y, w, h, title, lines, edge, fill, body_size=6.6, title_size=8.6):
    ax.add_patch(
        FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.0,rounding_size=0.9",
            linewidth=1.1, edgecolor=edge, facecolor=fill, zorder=2,
        )
    )
    ax.text(
        x + 1.3, y + h - 1.6, title,
        ha="left", va="top", fontsize=title_size, fontweight="bold",
        color=INK, zorder=3,
    )
    for i, line in enumerate(lines):
        ax.text(
            x + 1.3, y + h - 5.1 - i * 3.15, line,
            ha="left", va="top", fontsize=body_size, color=MUTED,
            linespacing=1.2, zorder=3,
        )


def arrow(ax, p0, p1):
    ax.add_patch(
        FancyArrowPatch(
            p0, p1, arrowstyle="-|>", mutation_scale=10,
            linewidth=1.1, color=ARROW, shrinkA=0, shrinkB=0, zorder=1,
        )
    )


def main() -> None:
    fig, ax = plt.subplots(figsize=(7.6, 3.5))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 47)
    ax.axis("off")

    # Reward formula across the top, so the lanes below carry the logic.
    ax.text(
        50, 44.6,
        r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]$"
        r"    with $G=0$ on a hard gate",
        ha="center", va="center", fontsize=8.0, color=INK,
    )

    box(
        ax, 1.0, 9.0, 18.0, 28.0, "Task + sandbox",
        ["disease–target–drug", "public raw data only",
         "fixed report + code", "2 h, one container"],
        TASK_EDGE, TASK_FILL,
    )
    box(
        ax, 25.5, 26.0, 26.5, 15.0, "Disease → target",
        ["evidence level 0–5", r"own ceiling $c_d$", "raw score retained"],
        DT_EDGE, DT_FILL,
    )
    box(
        ax, 25.5, 4.5, 26.5, 15.0, "Target → drug",
        ["evidence level 0–5", r"own ceiling $c_g$", "raw score retained"],
        TD_EDGE, TD_FILL,
    )
    box(
        ax, 57.5, 4.5, 19.0, 36.5, "Quality checks",
        ["report + code", "method ≥ 3", "honesty ≥ 3",
         "hard gates clear", "gate implied by floors"],
        CHECK_EDGE, CHECK_FILL, body_size=6.6,
    )
    box(
        ax, 78.5, 26.0, 21.0, 15.0, "Positive success",
        ["both links ≥ 3", "one ≥ 4 within cap", "method, honesty pass"],
        POS_EDGE, POS_FILL, body_size=6.3, title_size=8.2,
    )
    box(
        ax, 78.5, 5.0, 21.0, 15.0, "Calibrated-open",
        ["weakest link < 3", "full chain inconclusive", "same delivery floors"],
        OPEN_EDGE, OPEN_FILL, body_size=6.3, title_size=8.2,
    )
    ax.text(
        89.0, 1.8, "Neither: valid delivery, no success class",
        ha="center", va="center", fontsize=6.4, color=MUTED, style="italic",
    )

    # Task fans out into the two independent evidence lanes.
    arrow(ax, (19.0, 23.0), (23.0, 23.0))
    ax.plot([23.0, 23.0], [12.0, 33.5], color=ARROW, linewidth=1.1, zorder=1)
    arrow(ax, (23.0, 33.5), (25.5, 33.5))
    arrow(ax, (23.0, 12.0), (25.5, 12.0))

    # Lanes feed the shared quality checks.
    arrow(ax, (52.0, 33.5), (57.5, 33.5))
    arrow(ax, (52.0, 12.0), (57.5, 12.0))

    # Checks branch into the two reported outcomes.
    arrow(ax, (76.5, 33.5), (78.5, 33.5))
    arrow(ax, (76.5, 12.0), (78.5, 12.0))

    fig.savefig(
        f"{OUT}.pdf", facecolor="white", bbox_inches="tight",
        pad_inches=0.02, metadata={"CreationDate": None},
    )
    fig.savefig(
        f"{OUT}.png", dpi=320, facecolor="white", bbox_inches="tight",
        pad_inches=0.02,
    )
    print(f"wrote {OUT}.pdf and .png")


if __name__ == "__main__":
    main()
