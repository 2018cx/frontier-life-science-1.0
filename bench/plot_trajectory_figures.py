#!/usr/bin/env python3
"""Paper figures for the strict endpoint and the trajectory analysis."""
from __future__ import annotations

import json
import math
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
DATA = json.load(open(ROOT / "docs/assets/trajectory-analysis.json"))
GAPS = json.load(open(ROOT / "docs/assets/trajectory-gaps.json"))

LABELS = {
    "01": "IPF / TNIK / rentosertib",
    "02": "psoriasis / TYK2 / deucravacitinib",
    "03": "COVID-19 / AAK1 / baricitinib",
    "04": "ER+ breast / PRMT5 / pemrametostat",
    "05": "asthma / IL4R / dupilumab",
    "06": "Alzheimer / GLS / crizotinib",
    "08": "AD-TDP-43 / TYK2 / deucravacitinib",
    "09": "mesothelioma / BUB1 / BAY-1816032",
    "10": "COVID-19 / PARP1 / CVL218",
    "11": "CF / CFTR F312del / ivacaftor",
    "12": "ccRCC / HIF-2A / belzutifan",
    "13": "CML / BCR-ABL1 / imatinib",
    "14": "HER2+ breast / ERBB2 / trastuzumab",
    "15": "EGFR NSCLC / EGFR / osimertinib",
    "16": "melanoma / BRAF / vemurafenib",
    "17": "ATTR-CM / TTR / tafamidis",
    "18": "migraine / CGRP / erenumab",
    "19": "allergic rhinitis / HRH1 / chlorphenamine",
    "20": "GERD / ATP4A / omeprazole",
    "21": "pain / fever / PTGS / ibuprofen",
    "22": "asthma / ADRB2 / salbutamol",
    "23": "hypertension / CACNA1C / nifedipine",
    "24": "gout / XDH / allopurinol",
}

OUTCOME = {
    "strict": ("#1b6b45", "strict full chain"),
    "partial": ("#5b7fa6", "two-link partial"),
    "open": ("#b7c9d9", "calibrated open"),
    "neither": ("#c2503a", "neither"),
}
GAP_COLOR = {
    "causal": "#b5523b",
    "direct": "#d08b2c",
    "functional": "#5b7fa6",
    "none": "#2f7d4f",
}
GAP_LABEL = {
    "causal": "causal / mediation",
    "direct": "direct engagement",
    "functional": "functional / selectivity",
    "none": "no strict gap",
}


def outcome(r: dict) -> str:
    if r["full_chain"] == "supported":
        return "strict"
    if r["positive_success"]:
        return "partial"
    if r["calibrated_open_success"]:
        return "open"
    return "neither"


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=2)


def figure_strict(out: Path) -> None:
    rows = sorted(DATA["tasks"], key=lambda r: (-r["reward"], r["task"]))
    fig, ax = plt.subplots(figsize=(6.5, 5.55), dpi=320)
    names = [f"{r['task'][:2]}  {LABELS[r['task'][:2]]}" for r in rows]
    colors = [OUTCOME[outcome(r)][0] for r in rows]
    bars = ax.barh(range(len(rows)), [r["reward"] for r in rows], color=colors, height=0.72)
    for bar, r in zip(bars, rows):
        ax.text(r["reward"] + 0.012, bar.get_y() + bar.get_height() / 2,
                f"{r['reward']:.3f}", va="center", fontsize=5.9, color="#1f1f1f")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(names, fontsize=6.2)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if r["full_chain"] == "supported":
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    ax.axvline(0.747, color="#444444", linestyle="--", linewidth=0.8)
    ax.text(0.747, -0.9, "mean = 0.747", ha="center", va="bottom", fontsize=5.8, color="#444444", bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax.set_xlim(0, 1.03)
    ax.set_xlabel("reward (0–1)", fontsize=7.0)
    ax.tick_params(axis="x", labelsize=6.4)
    style(ax)

    counts = {k: sum(1 for r in rows if outcome(r) == k) for k in OUTCOME}
    handles = [Patch(facecolor=OUTCOME[k][0], label=f"{OUTCOME[k][1]} ({counts[k]})")
               for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.105),
              ncol=4, fontsize=5.9, frameon=False, handlelength=1.0, columnspacing=1.1)

    strong = [r for r in rows if min(r["links"].values()) >= 0.8]
    fig.text(0.008, 0.972,
             "strict endpoint: one of 23 submissions closes the disease–target–drug chain",
             fontsize=8.8, color="#1f1f1f", fontweight="bold")
    fig.text(0.008, 0.944,
             "Codex + step-5 · FreeHand judge, one sample · 23 of 24 tasks completed · task 07 excluded",
             fontsize=6.2, color="#444444")
    fig.text(0.008, 0.918,
             f"{len(strong)} submissions rebuild both links to 0.8+; only #13 closes the chain.",
             fontsize=6.0, color="#8a3b2a")
    fig.text(0.008, 0.018,
             "Strict = full-chain verdict supported. Partial = both links clear the floor, full chain inconclusive.\n"
             "Open = calibrated-open success. Neither = no link reaches 0.8 and no accepted open conclusion.",
             fontsize=5.1, color="#5b5b5b", linespacing=1.45)
    fig.subplots_adjust(left=0.36, right=0.985, top=0.885, bottom=0.205)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def figure_case(out: Path) -> None:
    rows = {r["task"][:2]: r for r in DATA["tasks"]}
    a, b = rows["05"], rows["13"]
    dims = [("disease", "disease_target"), ("drug", "drug_target"), ("method", "method"), ("honesty", "honesty")]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.5, 3.55), dpi=320,
                                 gridspec_kw={"width_ratios": [1.0, 1.15], "wspace": 0.52})
    x = np.arange(len(dims))
    width = 0.34
    av = [a["links"][k] * 5 if k in a["links"] else a[k] * 5 for _, k in dims]
    bv = [b["links"][k] * 5 if k in b["links"] else b[k] * 5 for _, k in dims]
    ax.bar(x - width / 2, av, width, color="#b5523b", label=f"05 asthma (R={a['reward']:.3f})")
    ax.bar(x + width / 2, bv, width, color="#2f7d4f", label=f"13 CML (R={b['reward']:.3f})")
    for i, (v1, v2) in enumerate(zip(av, bv)):
        ax.text(i - width / 2, v1 + 0.10, f"{v1:.0f}", ha="center", fontsize=6.0)
        ax.text(i + width / 2, v2 + 0.10, f"{v2:.0f}", ha="center", fontsize=6.0)
    ax.set_xticks(x)
    ax.set_xticklabels([d[0] for d in dims], fontsize=6.3)
    ax.set_ylim(0, 6.1)
    ax.set_ylabel("score (0–5)", fontsize=6.4)
    ax.set_title("A  graded profile", loc="left", fontsize=7.6)
    ax.legend(fontsize=5.1, frameon=False, loc="upper center", ncol=2,
              handlelength=1.0, columnspacing=1.2, borderaxespad=0.2)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=2, labelsize=6.0)

    # Evidence ladder: measured = direct/controlled, half = partial/clinical
    # consensus, open = absent.  Read top to bottom.
    ladder = [
        ("association", 1, 1),
        ("causal / mediation", 0, 0.5),
        ("direct binding", 1, 1),
        ("functional", 0, 1),
        ("full chain", 0, 1),
    ]
    bx.set_xlim(-0.15, 1.95)
    bx.set_ylim(len(ladder) - 0.25, -0.65)
    bx.set_yticks(range(len(ladder)))
    bx.set_yticklabels([row[0] for row in ladder], fontsize=6.2)
    bx.set_xticks([0, 1])
    bx.set_xticklabels(["05 asthma", "13 CML"], fontsize=6.2)
    bx.xaxis.tick_top()
    bx.tick_params(length=0, pad=2)
    for side in ("top", "right", "left", "bottom"):
        bx.spines[side].set_visible(False)
    bx.set_title("B  what the score does not say", loc="left", fontsize=7.6)
    for i, (name, v05, v13) in enumerate(ladder):
        for j, val in enumerate((v05, v13)):
            if val == 1:
                face, edge, txt = "#2f7d4f", "#2f7d4f", "●"
                color = "white"
            elif val == 0.5:
                face, edge, txt = "#e7b96b", "#b9822c", "◐"
                color = "#3a2a12"
            else:
                face, edge, txt = "white", "#b5523b", "○"
                color = "#b5523b"
            bx.scatter([j], [i], s=185, marker="s", facecolor=face, edgecolor=edge, linewidth=0.8, zorder=2)
            bx.text(j, i, txt, ha="center", va="center", fontsize=9.0, color=color, zorder=3)
    bx.text(0.5, 4.62, "● measured    ◐ partial / clinical consensus    ○ absent",
            transform=bx.transData, ha="center", va="bottom", fontsize=5.1, color="#555555")

    fig.text(0.008, 0.968,
             "same score, different evidence: 05 has the highest reward but no mediation",
             fontsize=8.4, color="#1f1f1f", fontweight="bold")
    fig.text(0.008, 0.025,
             "05: strong IL4R genetics and a dupilumab co-crystal, but no IL4R→STAT6→asthma mediation.\n"
             "13: fusion reads, a co-crystal, and an expression reversal; genetic necessity remains untested.",
             fontsize=5.2, color="#555555", linespacing=1.35)
    fig.subplots_adjust(left=0.10, right=0.985, top=0.80, bottom=0.17)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def figure_gaps(out: Path) -> None:
    counts = GAPS["counts"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.5, 2.85), dpi=320,
                                 gridspec_kw={"width_ratios": [1.0, 1.1], "wspace": 0.42})
    order = ["causal", "direct", "functional", "none"]
    vals = [counts[k] for k in order]
    bars = ax.barh(range(len(order)), vals, color=[GAP_COLOR[k] for k in order], height=0.62)
    for bar, v in zip(bars, vals):
        ax.text(v + 0.2, bar.get_y() + bar.get_height() / 2, str(v), va="center", fontsize=7.0)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([GAP_LABEL[k] for k in order], fontsize=6.4)
    ax.invert_yaxis()
    ax.set_xlim(0, 15)
    ax.set_xlabel("tasks", fontsize=6.5)
    ax.set_title("A  primary unresolved gap", loc="left", fontsize=7.6)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=2, labelsize=6.0)

    xs = [r["steps"] for r in DATA["tasks"]]
    ys = [r["reward"] for r in DATA["tasks"]]
    gap_by_task = {r["task"]: r["gap"] for r in GAPS["tasks"]}
    colors = [GAP_COLOR[gap_by_task[r["task"][:2]]] for r in DATA["tasks"]]
    bx.scatter(xs, ys, c=colors, s=26, alpha=0.85, edgecolor="white", linewidth=0.5)
    # least-squares line
    mx, my = statistics.mean(xs), statistics.mean(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    intercept = my - slope * mx
    xx = np.linspace(min(xs), max(xs), 50)
    bx.plot(xx, intercept + slope * xx, color="#444444", linewidth=0.8, linestyle="--")
    r = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(
        sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    bx.text(0.03, 0.95, f"r = {r:.3f}", transform=bx.transAxes, fontsize=6.8,
            va="top", color="#333333")
    bx.text(0.03, 0.06, "color = primary gap\n5,158 steps · 18.8 h · 494M input tokens",
            transform=bx.transAxes, fontsize=5.0, va="bottom", color="#666666", linespacing=1.35)
    bx.set_xlabel("agent steps", fontsize=6.5)
    bx.set_ylabel("reward", fontsize=6.5)
    bx.set_ylim(0.45, 0.98)
    bx.set_title("B  effort does not buy closure", loc="left", fontsize=7.6)
    bx.grid(color="#eeeeee", linewidth=0.5)
    bx.set_axisbelow(True)
    for side in ("top", "right"):
        bx.spines[side].set_visible(False)
    bx.tick_params(length=2, labelsize=6.0)
    fig.text(0.008, 0.965, "where the chain breaks: causal evidence is the dominant gap",
             fontsize=8.4, color="#1f1f1f", fontweight="bold")
    fig.text(0.008, 0.025,
             "Labels are a qualitative reading of each report and judge rationale; see Appendix Table for task-level coding.",
             fontsize=5.2, color="#555555")
    fig.subplots_adjust(left=0.19, right=0.985, top=0.82, bottom=0.19)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def main() -> None:
    figure_strict(ROOT / "docs/assets/benchmark-v7-paper")
    figure_case(ROOT / "docs/assets/case-05-13-paper")
    figure_gaps(ROOT / "docs/assets/trajectory-gaps-paper")


if __name__ == "__main__":
    main()
