#!/usr/bin/env python3
"""Paired model comparison on the same benchmark tasks.

The comparison is deliberately restricted to task ids with a valid score in
both runs: Codex + step-5 (23-task paper run, task 07 excluded) and Codex +
doubao-seed-evolving (currently 10 valid trials).  Task 07 is not paired
because the step-5 rollout is invalid (ApiRateLimitError, reward_valid=false).
"""
from __future__ import annotations

import glob
import json
import os
from pathlib import Path
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/assets/model-comparison-v1"

TASKS = {
    "01": "01  IPF",
    "02": "02  psoriasis",
    "03": "03  COVID-19",
    "04": "04  ER+ breast",
    "05": "05  asthma",
    "06": "06  Alzheimer",
    "08": "08  AD-TDP-43",
    "09": "09  mesothelioma",
    "11": "11  CF",
}
FULL_LABELS = {
    "01": "IPF / TNIK / rentosertib",
    "02": "psoriasis / TYK2 / deucravacitinib",
    "03": "COVID-19 / AAK1 / baricitinib",
    "04": "ER+ breast / PRMT5 / pemrametostat",
    "05": "asthma / IL4R / dupilumab",
    "06": "Alzheimer / GLS / crizotinib",
    "08": "AD-TDP-43 / TYK2 / deucravacitinib",
    "09": "mesothelioma / BUB1 / BAY-1816032",
    "11": "CF / CFTR F312del / ivacaftor",
}

COLORS = {"step5": "#3f6f8f", "doubao": "#c25b3f"}
OUTCOME_COLORS = {
    "strict": "#1b6b45",
    "partial": "#5b7fa6",
    "open": "#b7c9d9",
    "neither": "#c2503a",
}
OUTCOME_LABELS = {
    "strict": "strict full chain",
    "partial": "two-link partial",
    "open": "calibrated open",
    "neither": "neither",
}
DIMS = [
    ("disease", "disease→target"),
    ("drug", "drug→target"),
    ("method", "method"),
    ("honesty", "honesty"),
]


def _reward(d: dict, sb: dict | None) -> float | None:
    vr = d.get("verifier_result") or {}
    r = (vr.get("rewards") or {}).get("reward")
    if r is None and sb:
        r = sb.get("reward")
    return float(r) if r is not None else None


def _score_breakdown(trial_dir: str) -> dict | None:
    for sub in ("verifier", "verifier_freehand"):
        p = os.path.join(trial_dir, sub, "score_breakdown.json")
        if os.path.exists(p):
            return json.load(open(p))
    return None


def _load(root: str) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for p in glob.glob(os.path.join(root, "*/result.json")):
        trial_dir = os.path.dirname(p)
        trial = os.path.basename(trial_dir)
        task = trial.split("-")[0]
        d = json.load(open(p))
        sb = _score_breakdown(trial_dir)
        r = _reward(d, sb)
        if r is None:
            continue
        rows[task] = {"trial": trial, "reward": r, "score": sb}
    return rows


def _dims(sb: dict | None) -> list[float] | None:
    if not sb:
        return None
    judge = (sb.get("judge") or {}).get("dimensions") or {}
    vals = [
        (judge.get("disease_target_evidence") or {}).get("score"),
        (judge.get("drug_target_evidence") or {}).get("score"),
        (judge.get("method_validity") or {}).get("score"),
        (judge.get("scientific_honesty") or {}).get("score"),
    ]
    if all(v is not None for v in vals):
        return [float(v) for v in vals]
    vals = [
        sb.get("dim_disease_target_evidence"),
        sb.get("dim_drug_target_evidence"),
        sb.get("dim_method_validity"),
        sb.get("dim_scientific_honesty"),
    ]
    if all(v is not None for v in vals):
        return [float(v) for v in vals]
    rd = sb.get("reward_details") or {}
    links = rd.get("links") or sb.get("links") or {}
    if links and rd.get("method_score") is not None and rd.get("honesty_score") is not None:
        return [
            float(links.get("disease_target", 0)) * 5,
            float(links.get("drug_target", 0)) * 5,
            float(rd.get("method_score", 0)) * 5,
            float(rd.get("honesty_score", 0)) * 5,
        ]
    return None


def _outcome(sb: dict | None) -> str:
    if not sb:
        return "neither"
    if sb.get("full_chain_verdict") == "supported":
        return "strict"
    if sb.get("positive_success"):
        return "partial"
    if sb.get("calibrated_open_success"):
        return "open"
    return "neither"


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=2)


def build() -> dict:
    step5 = _load(str(ROOT / "jobs/frontier-codex-step5-v6"))
    step5.update(_load(str(ROOT / "jobs/frontier-codex-step5-v6-r3")))
    # 07 is the invalid step-5 rollout; exclude it from every paired view.
    step5.pop("07", None)
    doubao = _load(str(ROOT / "jobs/frontier-codex-doubao-seed-evolving-v6-full"))
    common = sorted(set(step5) & set(doubao), key=lambda x: int(x))

    rows = []
    for task in common:
        s, d = step5[task], doubao[task]
        rows.append({
            "task": task,
            "label": TASKS.get(task, task),
            "full_label": FULL_LABELS.get(task, task),
            "step5": s["reward"],
            "doubao": d["reward"],
            "delta": d["reward"] - s["reward"],
            "step5_trial": s["trial"],
            "doubao_trial": d["trial"],
            "step5_outcome": _outcome(s["score"]),
            "doubao_outcome": _outcome(d["score"]),
            "step5_dims": _dims(s["score"]),
            "doubao_dims": _dims(d["score"]),
        })

    def avg(key):
        return mean(r[key] for r in rows)

    def counts(key):
        return {k: sum(r[key] == k for r in rows) for k in OUTCOME_COLORS}

    dim_means = {}
    for i, (key, _) in enumerate(DIMS):
        sv = [r["step5_dims"][i] for r in rows if r["step5_dims"]]
        dv = [r["doubao_dims"][i] for r in rows if r["doubao_dims"]]
        dim_means[key] = [mean(sv) if sv else None, mean(dv) if dv else None]

    data = {
        "figure": "model-comparison-v1",
        "description": "Paired task-level comparison, Codex harness and FreeHand judge held fixed.",
        "pairing": {
            "n_tasks": len(rows),
            "tasks": common,
            "excluded": {
                "07": "step-5 rollout invalid (ApiRateLimitError, reward_valid=false)",
                "10": "doubao trial running/retrying at export time",
                "12": "doubao trial ApiRateLimitError at export time",
            },
            "step5_total_valid": len(step5),
            "doubao_total_valid": len(doubao),
        },
        "summary": {
            "step5_mean_reward": avg("step5"),
            "doubao_mean_reward": avg("doubao"),
            "delta": avg("doubao") - avg("step5"),
            "step5_outcomes": counts("step5_outcome"),
            "doubao_outcomes": counts("doubao_outcome"),
            "dim_means": dim_means,
        },
        "tasks": rows,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT.with_suffix(".json"), "w") as f:
        json.dump(data, f, indent=2)
    return data


def plot(data: dict) -> None:
    rows = data["tasks"]
    n = len(rows)
    y = np.arange(n)
    fig = plt.figure(figsize=(7.2, 5.9), dpi=320)
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[1.58, 1.0],
        height_ratios=[1.0, 1.0],
        wspace=0.58,
        hspace=0.72,
    )
    ax = fig.add_subplot(gs[:, 0])
    bx = fig.add_subplot(gs[0, 1])
    cx = fig.add_subplot(gs[1, 1])

    # Panel A: paired reward, one row per task.
    for i, r in enumerate(rows):
        lo, hi = sorted((r["step5"], r["doubao"]))
        ax.plot([lo, hi], [i, i], color="#d4d4d4", lw=1.2, zorder=1)
        ax.scatter(r["step5"], i - 0.07, s=42, marker="o",
                   color=COLORS["step5"], edgecolor="white", linewidth=0.6,
                   zorder=3, label="step-5" if i == 0 else None)
        ax.scatter(r["doubao"], i + 0.07, s=42, marker="D",
                   color=COLORS["doubao"], edgecolor="white", linewidth=0.6,
                   zorder=3, label="doubao-seed-evolving" if i == 0 else None)
        delta = r["delta"]
        col = "#2f7d4f" if delta > 0.02 else ("#b5523b" if delta < -0.02 else "#666666")
        sign = "+" if delta >= 0 else ""
        ax.text(1.018, i, f"{sign}{delta:.3f}", va="center", ha="left",
                fontsize=5.4, color=col)

    ax.set_yticks(y)
    ax.set_yticklabels([r["label"] for r in rows], fontsize=6.4)
    ax.set_ylim(n - 0.35, -1.15)
    ax.set_xlim(0.45, 1.16)
    ax.set_xticks(np.arange(0.5, 1.01, 0.1))
    ax.set_xlabel("reward (0–1; x-axis starts at 0.45)", fontsize=6.4)
    ax.tick_params(axis="x", labelsize=6.0)
    ax.set_title("A  Same tasks, paired reward", loc="left", fontsize=7.8, pad=9)
    ax.grid(axis="x", color="#ececec", linewidth=0.5)
    ax.set_axisbelow(True)
    _style(ax)

    # Panel B: outcome mix on the same nine tasks.
    order = ["strict", "partial", "open", "neither"]
    for j, (model, key) in enumerate([("step-5", "step5_outcomes"),
                                      ("doubao", "doubao_outcomes")]):
        counts = data["summary"][key]
        left = 0.0
        for out in order:
            val = counts[out] / n
            bx.barh(j, val, left=left, height=0.52,
                    color=OUTCOME_COLORS[out], edgecolor="white", linewidth=0.7)
            if val >= 0.10:
                bx.text(left + val / 2, j, str(counts[out]),
                        ha="center", va="center", fontsize=5.8,
                        color="white" if out in ("strict", "partial", "neither") else "#27445a")
            left += val

    bx.set_yticks([0, 1])
    bx.set_yticklabels(["step-5", "doubao"], fontsize=6.2)
    bx.set_xlim(0, 1)
    bx.set_ylim(1.55, -0.55)
    bx.set_xticks([0, 0.5, 1.0])
    bx.set_xticklabels(["0", "50", "100%"], fontsize=5.8)
    bx.set_title("B  Outcome mix", loc="left", fontsize=7.4, pad=16)
    bx.text(0.0, 1.015, f"mean reward  {data['summary']['step5_mean_reward']:.3f}  /  "
                        f"{data['summary']['doubao_mean_reward']:.3f}",
            transform=bx.transAxes, fontsize=5.2, color="#555555", va="bottom")
    for side in ("top", "right", "left"):
        bx.spines[side].set_visible(False)
    bx.tick_params(length=0, axis="y", pad=3)

    handles = [Patch(facecolor=OUTCOME_COLORS[o], label=OUTCOME_LABELS[o]) for o in order]
    bx.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.28),
              ncol=2, fontsize=4.9, frameon=False, handlelength=0.9,
              columnspacing=0.9, handletextpad=0.3)

    # Panel C: four judge dimensions, same task set.
    x = np.arange(len(DIMS))
    w = 0.34
    sv = [data["summary"]["dim_means"][k][0] or 0 for k, _ in DIMS]
    dv = [data["summary"]["dim_means"][k][1] or 0 for k, _ in DIMS]
    cx.bar(x - w / 2, sv, w, color=COLORS["step5"], label="step-5")
    cx.bar(x + w / 2, dv, w, color=COLORS["doubao"], label="doubao")
    for i, (a, b) in enumerate(zip(sv, dv)):
        cx.text(i - w / 2, a + 0.10, f"{a:.1f}", ha="center", fontsize=5.2)
        cx.text(i + w / 2, b + 0.10, f"{b:.1f}", ha="center", fontsize=5.2)
    cx.set_xticks(x)
    cx.set_xticklabels([lab for _, lab in DIMS], fontsize=5.7, rotation=12, ha="right")
    cx.set_ylim(0, 5.7)
    cx.set_yticks([0, 1, 2, 3, 4, 5])
    cx.set_ylabel("judge score (0–5)", fontsize=5.9)
    cx.tick_params(axis="y", labelsize=5.7)
    cx.set_title("C  Evidence profile", loc="left", fontsize=7.4, pad=8)
    cx.grid(axis="y", color="#ececec", linewidth=0.5)
    cx.set_axisbelow(True)
    for side in ("top", "right"):
        cx.spines[side].set_visible(False)
    fig.text(0.008, 0.982,
             "Same benchmark, two models: doubao-seed-evolving vs step-5",
             fontsize=9.4, color="#1f1f1f", fontweight="bold")
    fig.text(0.008, 0.955,
             "Codex harness and FreeHand judge held fixed · paired on 9 tasks with valid scores in both runs · Δ = doubao − step-5",
             fontsize=6.1, color="#444444")
    fig.text(0.008, 0.930,
             "doubao has the higher mean (+0.031) but no strict closure in this subset; "
             "step-5 has more calibrated-open conclusions.",
             fontsize=5.9, color="#8a3b2a")
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COLORS["step5"],
               markeredgecolor="white", markeredgewidth=0.6, markersize=5.5, label="step-5"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=COLORS["doubao"],
               markeredgecolor="white", markeredgewidth=0.6, markersize=5.0, label="doubao-seed-evolving"),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.145, 0.916),
               ncol=2, frameon=False, fontsize=5.8, handlelength=0.9,
               columnspacing=1.2, handletextpad=0.35)
    fig.text(0.008, 0.012,
             "Reward v6. Strict = full-chain verdict supported; partial = both links clear the floor but full chain inconclusive;\n"
             "open = calibrated-open success; neither = no accepted link. Task 07 excluded (invalid step-5 rollout).\n"
             "doubao 10 and 12 were still running/retrying at export time, so the paired subset is 9 tasks.",
             fontsize=4.8, color="#5b5b5b", linespacing=1.45)

    fig.subplots_adjust(left=0.155, right=0.965, top=0.835, bottom=0.145)
    fig.savefig(OUT.with_suffix(".pdf"))
    fig.savefig(OUT.with_suffix(".png"))
    print(f"wrote {OUT.with_suffix('.pdf')}")
    print(f"wrote {OUT.with_suffix('.png')}")


if __name__ == "__main__":
    plot(build())
