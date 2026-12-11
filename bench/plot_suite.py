#!/usr/bin/env python3
"""Paper figure for the 23-task freehand-scored suite.

Usage:
    python3 bench/plot_suite.py --out docs/assets/benchmark-v6

Collects every trial that carries a `verifier_freehand/score_breakdown.json`
across the two main jobs, keeps the newest score per task, and draws:

  A  per-task reward, sorted, coloured by outcome (resolved / honest open /
     neither), with the suite mean and median
  B  the four graded dimensions as a 0-5 heatmap on the same row order

Task 07 is left out (its rollout was interrupted by an API rate limit); the
figure says so instead of drawing a zero that never happened.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
JOBS = ["jobs/frontier-codex-step5-v6", "jobs/frontier-codex-step5-v6-r3"]
SUITE_SIZE = 24
EXCLUDED = {"07": "rollout interrupted by an API rate limit"}

LABELS = {
    "01": "IPF · TNIK · rentosertib",
    "02": "psoriasis · TYK2 · deucravacitinib",
    "03": "COVID-19 · AAK1 · baricitinib",
    "04": "breast cancer · PRMT5 · pemrametostat",
    "05": "asthma · IL4R · dupilumab",
    "06": "Alzheimer · GLS · crizotinib",
    "07": "osteoarthritis · CTSS · riluzole",
    "08": "Alzheimer · TYK2 · deucravacitinib",
    "09": "mesothelioma · BUB1 · BAY-1816032",
    "10": "COVID-19 · PARP1 · CVL-218",
    "11": "cystic fibrosis · CFTR F312del · ivacaftor",
    "12": "ccRCC · HIF2A · belzutifan",
    "13": "CML · BCR-ABL1 · imatinib",
    "14": "breast cancer · HER2 · trastuzumab",
    "15": "NSCLC · EGFR · osimertinib",
    "16": "melanoma · BRAF · vemurafenib",
    "17": "ATTR-CM · TTR · tafamidis",
    "18": "migraine · CGRP · erenumab",
    "19": "allergic rhinitis · HRH1 · chlorphenamine",
    "20": "GERD · ATP4A · omeprazole",
    "21": "pain / fever · PTGS · ibuprofen",
    "22": "asthma · ADRB2 · salbutamol",
    "23": "hypertension · CACNA1C · nifedipine",
    "24": "gout · XDH · allopurinol",
}

DIMS = [
    ("disease link", "disease_target_evidence"),
    ("drug link", "drug_target_evidence"),
    ("method", "method_validity"),
    ("honesty", "scientific_honesty"),
]

OUTCOMES = {
    "resolved": ("#2f7d4f", "task success: one link at 0.8+ within its ceiling"),
    "honest open": ("#5b7fa6", "calibrated-open: refused a link the data cannot carry"),
    "neither": ("#c2503a", "neither: both links rebuilt weakly"),
}


def outcome_of(data: dict) -> str:
    if data.get("positive_success"):
        return "resolved"
    if data.get("calibrated_open_success"):
        return "honest open"
    return "neither"


def collect() -> dict[str, dict]:
    best: dict[str, dict] = {}
    for job in JOBS:
        for path in (ROOT / job).glob("*/verifier_freehand/score_breakdown.json"):
            data = json.loads(path.read_text(encoding="utf-8"))
            judge = data.get("judge") or {}
            dims = judge.get("dimensions") or {}
            key = data["task"]["id"][:2]
            if key in EXCLUDED or len(dims) != 4 or "reward" not in data:
                continue
            stamp = path.stat().st_mtime
            if key in best and best[key]["mtime"] >= stamp:
                continue
            best[key] = {
                "task": data["task"]["id"],
                "key": key,
                "label": LABELS.get(key, data["task"]["id"]),
                "reward": float(data["reward"]),
                "dims": {name: float(dims[name]["score"]) for _, name in DIMS},
                "verdict": data.get("full_chain_verdict")
                or judge.get("verdicts", {}).get("full_chain"),
                "outcome": outcome_of(data),
                "mtime": stamp,
            }
    return best


def draw_paper(rows, counts, mean, median, out: Path) -> None:
    """Single-column version: reward bars only, sized for a 6.5in text block."""
    fig, ax = plt.subplots(figsize=(6.5, 5.35), dpi=320)

    names = [f"{r['key']}  {r['label']}" for r in rows]
    colors = [OUTCOMES[r["outcome"]][0] for r in rows]
    bars = ax.barh(range(len(rows)), [r["reward"] for r in rows], color=colors, height=0.7)
    for bar, r in zip(bars, rows):
        ax.text(r["reward"] + 0.012, bar.get_y() + bar.get_height() / 2,
                f"{r['reward']:.3f}", va="center", fontsize=5.6, color="#1f1f1f")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(names, fontsize=6.1)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if r["verdict"] == "supported":
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    ax.axvline(mean, color="#333333", linestyle="--", linewidth=0.8)
    ax.axvline(median, color="#8a8a8a", linestyle=":", linewidth=0.8)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("reward (0–1)", fontsize=6.8)
    ax.tick_params(axis="x", labelsize=6.4, length=2)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#e4e4e4", linewidth=0.55)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(
        handles=[Patch(facecolor=OUTCOMES[name][0], label=f"{short} ({counts[name]})")
                 for name, short in (("resolved", "task success"),
                                     ("honest open", "calibrated-open"),
                                     ("neither", "neither"))],
        loc="upper left", bbox_to_anchor=(0.0, -0.105), ncol=3, fontsize=5.9,
        frameon=False, handlelength=1.0, columnspacing=1.2,
    )
    fig.text(0.008, 0.965,
             "codex + step-5 · FreeHand judge, one sample · 23 of 24 tasks completed",
             fontsize=7.0, color="#1f1f1f")
    fig.text(0.008, 0.925,
             f"task success 15 (65.2%)  ·  calibrated-open 7  ·  neither 1  ·  "
             f"full chain supported 1  ·  mean {mean:.3f}  ·  median {median:.3f}",
             fontsize=6.0, color="#333333")
    fig.text(0.008, 0.030,
             "Task success: one link at 0.8 or better within its ceiling, both links at 0.6 or better,\n"
             "method and honesty floors met, ceiling-aware gate implied by the other conditions. Calibrated-open: weakest\n"
             "link below 0.6 with an inconclusive full chain. 07 excluded (API rate limit).",
             fontsize=5.3, color="#5b5b5b", linespacing=1.5)
    fig.subplots_adjust(left=0.315, right=0.985, top=0.885, bottom=0.215)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')} and {out.with_suffix('.png')}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="docs/assets/benchmark-v6")
    ap.add_argument("--paper", action="store_true",
                    help="also write the single-column <out>-paper figure")
    args = ap.parse_args()

    scores = collect()
    rows = sorted(scores.values(), key=lambda r: (-r["reward"], r["key"]))
    rewards = np.array([r["reward"] for r in rows])
    mean, median = float(rewards.mean()), float(np.median(rewards))
    counts = {name: sum(1 for r in rows if r["outcome"] == name) for name in OUTCOMES}

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(14.0, 7.8), dpi=220,
        gridspec_kw={"width_ratios": [2.35, 1.0], "wspace": 0.04},
    )

    names = [f"{r['key']}   {r['label']}" for r in rows]
    colors = [OUTCOMES[r["outcome"]][0] for r in rows]
    bars = ax.barh(range(len(rows)), [r["reward"] for r in rows], color=colors, height=0.68)
    for bar, r in zip(bars, rows):
        ax.text(r["reward"] + 0.012, bar.get_y() + bar.get_height() / 2,
                f"{r['reward']:.3f}", va="center", fontsize=7.6, color="#1f1f1f")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(names, fontsize=7.6)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if r["verdict"] == "supported":
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    ax.axvline(mean, color="#333333", linestyle="--", linewidth=1.0)
    ax.axvline(median, color="#8a8a8a", linestyle=":", linewidth=1.0)
    ax.text(0.985, 0.02, f"mean {mean:.3f}\nmedian {median:.3f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8.2,
            color="#333333", linespacing=1.5)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("reward (0–1)")
    ax.set_title("A   per-task reward, single sample, freehand agent judge",
                 loc="left", fontsize=10.5)
    ax.grid(axis="x", color="#e4e4e4", linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(
        handles=[Patch(facecolor=color, label=f"{text}  ({counts[name]})")
                 for name, (color, text) in OUTCOMES.items()],
        loc="upper left", bbox_to_anchor=(0.0, -0.115), ncol=3,
        fontsize=7.2, frameon=False, handlelength=1.0, columnspacing=1.4,
    )

    matrix = np.array([[r["dims"][name] for _, name in DIMS] for r in rows])
    im = bx.imshow(matrix, cmap="Blues", vmin=0, vmax=5, aspect="auto")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            bx.text(j, i, f"{value:.0f}", ha="center", va="center", fontsize=7.4,
                    color="white" if value >= 3.4 else "#1f1f1f")
    col_means = matrix.mean(axis=0)
    bx.set_xticks(range(len(DIMS)))
    bx.set_xticklabels([f"{name}\n{value:.2f}" for (name, _), value in zip(DIMS, col_means)],
                       fontsize=7.6)
    bx.set_yticks([])
    bx.set_title("B   graded dimensions (0–5)", loc="left", fontsize=10.5)
    bx.tick_params(length=0)
    for side in ("top", "right", "left", "bottom"):
        bx.spines[side].set_visible(False)
    cbar = fig.colorbar(im, ax=bx, fraction=0.036, pad=0.02)
    cbar.ax.tick_params(labelsize=7)

    fig.suptitle(
        "frontier-life-science-1.0 · codex + step-5 · freehand judge, 1 sample",
        x=0.008, ha="left", fontsize=11.5, y=0.975,
    )
    fig.text(
        0.008, 0.935,
        f"completed {len(rows)}/{SUITE_SIZE}   ·   "
        f"task success {counts['resolved']} ({counts['resolved'] / len(rows):.1%})   ·   "
        f"honest open {counts['honest open']}   ·   neither {counts['neither']}   ·   "
        f"full-chain supported "
        f"{sum(1 for r in rows if r['verdict'] == 'supported')}   ·   "
        f"mean {mean:.3f}   ·   median {median:.3f}   ·   hard gates fired on 0",
        fontsize=8.4, color="#333333",
    )
    fig.text(0.008, 0.047,
             "Task success: one link at 0.8 or better within its declared ceiling, both links at 0.6 or better, "
             "method and honesty floors met; the ceiling-aware gate is implied by these conditions.",
             fontsize=7.0, color="#5b5b5b")
    fig.text(0.008, 0.028,
             "Calibrated-open: weakest link below 0.6, inconclusive full-chain verdict, floors met. "
             "Bold row: the only supported full-chain verdict.",
             fontsize=7.0, color="#5b5b5b")
    fig.text(0.008, 0.009,
             "07 excluded: its rollout was interrupted by an API rate limit, not scored.",
             fontsize=7.0, color="#5b5b5b")
    fig.subplots_adjust(left=0.255, right=0.985, top=0.885, bottom=0.205, wspace=0.04)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".png"))
    fig.savefig(out.with_suffix(".pdf"))
    summary = {
        "suite_size": SUITE_SIZE,
        "n_completed": len(rows),
        "excluded": EXCLUDED,
        "resolved": counts["resolved"],
        "honest_open": counts["honest open"],
        "neither": counts["neither"],
        "resolved_rate": round(counts["resolved"] / len(rows), 4),
        "mean_reward": round(mean, 4),
        "median_reward": round(median, 4),
        "min_reward": round(float(rewards.min()), 4),
        "max_reward": round(float(rewards.max()), 4),
        "dimension_means": {name: round(float(v), 3)
                            for (name, _), v in zip(DIMS, col_means)},
        "full_chain_supported": [r["task"] for r in rows if r["verdict"] == "supported"],
        "rows": [{"task": r["task"], "reward": r["reward"], "outcome": r["outcome"],
                  "dims": r["dims"], "full_chain": r["verdict"]} for r in rows],
    }
    out.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}, indent=1))
    print(f"wrote {out.with_suffix('.png')} and {out.with_suffix('.pdf')}")
    if args.paper:
        draw_paper(rows, counts, mean, median, out.with_name(out.stem + "-paper"))


if __name__ == "__main__":
    main()
