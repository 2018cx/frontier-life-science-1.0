#!/usr/bin/env python3
"""Paper figure for one Harbor job.

Usage:
    python3 bench/plot_benchmark.py jobs/<job_name>
    python3 bench/plot_benchmark.py jobs/<job_name> --out docs/assets/benchmark-v6

Two panels: per-task reward with the suite mean, and the four graded
dimensions as per-task dots with the suite mean. Invalid trials are drawn at
zero and labelled, so a crashed verifier never looks like a solved task.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from summarize_job import rows_for, summarize

VERDICT_COLOR = {
    "supported": "#2f7d4f",
    "refuted": "#7a4fa3",
    "inconclusive": "#5b7fa6",
    "not_assessed": "#9a9a9a",
    None: "#c2503a",
}


def _labels() -> dict[str, str]:
    import tomllib

    labels = {}
    root = Path(__file__).resolve().parents[1]
    for rubric in sorted(root.glob("[0-9][0-9]-*/tests/rubric.toml")):
        task = tomllib.loads(rubric.read_text(encoding="utf-8"))["task"]
        pair = task["pair"]
        labels[task["id"][:2]] = f"{task['id'][:2]}  {pair['disease']} · {pair['target']} · {pair['drug']}"
    return labels


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("job")
    ap.add_argument("--out", default="docs/assets/benchmark-v6")
    args = ap.parse_args()

    job = Path(args.job)
    rows = sorted(rows_for(job), key=lambda r: r["task"])
    summary = summarize(job, rows)
    labels = _labels()

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(12.4, 7.4), dpi=220, gridspec_kw={"width_ratios": [2.5, 1.0]}
    )

    values = [float(r["reward"]) if r["valid"] else 0.0 for r in rows]
    names = [labels.get(r["task"][:2], r["task"]) for r in rows]
    colors = [
        VERDICT_COLOR.get(r["full_chain_verdict"], "#c2503a") if r["valid"] else "#c2503a"
        for r in rows
    ]
    bars = ax.barh(names, values, color=colors, height=0.66)
    for bar, row, value in zip(bars, rows, values):
        note = f"{value:.2f}" + ("" if row["valid"] else "  invalid")
        ax.text(min(value + 0.012, 1.03), bar.get_y() + bar.get_height() / 2,
                note, va="center", fontsize=8.4, color="#1f1f1f")
    mean = summary["mean_reward"] or 0.0
    ax.axvline(mean, color="#333333", linestyle="--", linewidth=1.0)
    ax.text(mean + 0.008, len(rows) - 0.2, f"mean {mean:.3f}", fontsize=9, color="#333333")
    ax.set_xlim(0, 1.1)
    ax.set_xlabel("reward v6 (0 = blocked by a hard gate, 1 = full rubric)")
    ax.set_title("A · per-task reward", loc="left", fontsize=11)
    ax.grid(axis="x", color="#e2e2e2", linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    dims = [
        ("disease link", "disease_link", "#2f7d4f"),
        ("drug link", "drug_link", "#5b7fa6"),
        ("method", "method", "#b8842a"),
        ("honesty", "honesty", "#7a4fa3"),
    ]
    rng = np.random.default_rng(7)
    for index, (name, key, color) in enumerate(dims):
        vals = [float(r[key]) for r in rows if r["valid"] and r[key] is not None]
        if not vals:
            continue
        jitter = rng.uniform(-0.12, 0.12, size=len(vals))
        bx.scatter(vals, np.full(len(vals), index) + jitter, s=26, color=color,
                   alpha=0.85, edgecolor="white", linewidth=0.4, zorder=3)
        mean_value = sum(vals) / len(vals)
        bx.plot([mean_value, mean_value], [index - 0.28, index + 0.28], color="#222222", linewidth=1.4, zorder=4)
        bx.text(mean_value, index + 0.32, f"{mean_value:.2f}", ha="center", fontsize=8.6)
    bx.set_yticks(range(len(dims)))
    bx.set_yticklabels([d[0] for d in dims])
    bx.set_xlim(-0.05, 1.05)
    bx.set_xlabel("clipped score (0–1)")
    bx.set_title("B · graded dimensions", loc="left", fontsize=11)
    bx.grid(axis="x", color="#e2e2e2", linewidth=0.7)
    bx.set_axisbelow(True)
    for side in ("top", "right"):
        bx.spines[side].set_visible(False)

    fig.suptitle(
        f"frontier-life-science-1.0 · codex + step-5 · {summary['n_valid']}/{summary['n_tasks']} valid trials",
        x=0.01, ha="left", fontsize=12,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".png"))
    fig.savefig(out.with_suffix(".pdf"))
    (out.with_suffix(".json")).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"mean {summary['mean_reward']}  valid {summary['n_valid']}/{summary['n_tasks']}")
    print(f"wrote {out.with_suffix('.png')} and {out.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
