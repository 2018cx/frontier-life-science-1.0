#!/usr/bin/env python3
"""Plot per-task rewards from a Harbor job directory.

Usage:
    python3 bench/plot_scores.py                  # newest job under jobs/
    python3 bench/plot_scores.py jobs/<job_name>
    python3 bench/plot_scores.py jobs/<job_name> --out bench/scores

Writes <out>.png and <out>.csv. A trial without a valid reward (agent crashed,
verifier timed out) is drawn at 0 and marked as invalid, so the chart never
silently hides a failure.
"""

from __future__ import annotations

import argparse
import csv
import json
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

def _task_labels() -> dict[str, str]:
    labels = {}
    root = Path(__file__).resolve().parents[1]
    for rubric in sorted(root.glob("[0-9][0-9]-*/tests/rubric.toml")):
        task = tomllib.loads(rubric.read_text(encoding="utf-8"))["task"]
        pair = task["pair"]
        labels[task["id"][:2]] = (
            f"{task['id'][:2]} {pair['disease']} / {pair['target']} / {pair['drug']}"
        )
    return labels


TASK_LABELS = _task_labels()


def newest_job() -> Path:
    candidates = [p for p in Path("jobs").iterdir() if (p / "result.json").exists()]
    if not candidates:
        raise SystemExit("no job with result.json under jobs/")
    return max(candidates, key=lambda p: (p / "result.json").stat().st_mtime)


def trial_rows(job_dir: Path) -> list[dict]:
    """Read trial results from the job summary, falling back to each trial dir."""
    data = json.loads((job_dir / "result.json").read_text())
    raw = data.get("trial_results") or []
    if not raw:
        raw = [json.loads(p.read_text()) for p in sorted(job_dir.glob("*/results.json"))]

    rows = []
    for tr in raw:
        rewards = (tr.get("verifier_result") or {}).get("rewards") or {}
        reward = rewards.get("reward")
        rows.append(
            {
                "task": tr.get("task_name", "?"),
                "reward": float(reward) if reward is not None else None,
                "valid": bool(rewards),
                "error": (tr.get("exception_info") or {}).get("exception_type"),
            }
        )
    return rows


def label_for(task: str) -> str:
    return TASK_LABELS.get(task[:2], task)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("job", nargs="?", help="job directory (default: newest)")
    ap.add_argument("--out", default="bench/frontier-codex-step5", help="output stem")
    ap.add_argument("--title", default="frontier-life-science-1.0 · codex + step-5")
    args = ap.parse_args()

    job_dir = Path(args.job) if args.job else newest_job()
    rows = trial_rows(job_dir)
    rows.sort(key=lambda r: r["task"])

    values = [r["reward"] if r["reward"] is not None else 0.0 for r in rows]
    mean = sum(values) / len(values) if values else 0.0

    fig, ax = plt.subplots(figsize=(11, 6.2), dpi=180)
    colors = ["#2f7d4f" if v >= 0.5 else "#c2503a" for v in values]
    bars = ax.barh([label_for(r["task"]) for r in rows], values, color=colors, height=0.62)

    for bar, row, value in zip(bars, rows, values):
        note = f"{value:.3f}"
        if not row["valid"]:
            note += "  (invalid" + (f": {row['error']}" if row["error"] else "") + ")"
        ax.text(
            min(value + 0.012, 1.02),
            bar.get_y() + bar.get_height() / 2,
            note,
            va="center",
            fontsize=8.5,
            color="#222222",
        )

    ax.axvline(mean, color="#444444", linestyle="--", linewidth=1.1)
    ax.text(mean, len(rows) - 0.35, f" mean {mean:.3f}", fontsize=9, color="#444444")
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("reward (0 = any hard gate hit, 1 = full rubric)")
    ax.set_title(
        f"{args.title}\njob: {job_dir.name} · n={len(rows)}",
        fontsize=11.5,
        loc="left",
    )
    ax.grid(axis="x", color="#dddddd", linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(
        handles=[
            Patch(color="#2f7d4f", label="reward ≥ 0.5"),
            Patch(color="#c2503a", label="reward < 0.5 (incl. invalid)"),
        ],
        loc="lower right",
        frameon=False,
        fontsize=8.5,
    )
    fig.tight_layout()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".png"))
    with out.with_suffix(".csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["task", "reward", "valid", "error"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"job      {job_dir}")
    print(f"mean     {mean:.3f}")
    for row in rows:
        print(f"  {row['task']:<36} {row['reward'] if row['reward'] is not None else 'invalid'}")
    print(f"wrote    {out.with_suffix('.png')}")
    print(f"wrote    {out.with_suffix('.csv')}")


if __name__ == "__main__":
    main()
