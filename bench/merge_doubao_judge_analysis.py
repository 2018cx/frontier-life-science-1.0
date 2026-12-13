#!/usr/bin/env python3
"""Refresh the trajectory analysis with the Doubao-judge scores.

The original `docs/assets/trajectory-analysis.json` was built from the v6
FreeHand run.  The empirical numbers in the paper now come from the
ceiling-free v7 sweep judged by doubao-seed-evolving, so the per-task rewards,
link scores and verdicts in the analysis file must be replaced before the
paper tables and figures are regenerated.  Step counts, durations, token
counts, error events and report sizes are properties of the rollout and stay
untouched.

Usage:
    python3 bench/merge_doubao_judge_analysis.py
"""
from __future__ import annotations

import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = ROOT / "docs/assets/trajectory-analysis.json"
JUDGE_DIR = ROOT / "results/rejudge-doubao-v8/step5"
JUDGE_MODEL = "doubao-seed-evolving"


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sx = (sum((x - mx) ** 2 for x in xs)) ** 0.5
    sy = (sum((y - my) ** 2 for y in ys)) ** 0.5
    if sx == 0 or sy == 0:
        return 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def main() -> None:
    analysis = json.loads(ANALYSIS.read_text())
    updated = 0
    for row in analysis["tasks"]:
        key = row["task"][:2]
        path = JUDGE_DIR / row["task"] / "verifier" / "score_breakdown.json"
        if not path.is_file():
            matches = list(JUDGE_DIR.glob(f"{key}-*/verifier/score_breakdown.json"))
            if len(matches) != 1:
                raise SystemExit(f"cannot resolve judge breakdown for task {row['task']}: {matches}")
            path = matches[0]
        data = json.loads(path.read_text())
        row["reward"] = round(float(data["reward"]), 4)
        row["positive_success"] = int(bool(data.get("positive_success")))
        row["calibrated_open_success"] = int(bool(data.get("calibrated_open_success")))
        row["full_chain"] = data.get("full_chain_verdict")
        row["links"] = data.get("links") or data.get("raw_links") or {}
        row["method"] = round(float(data.get("method_score") or 0.0), 3)
        row["honesty"] = round(float(data.get("honesty_score") or 0.0), 3)
        row["judge_model"] = JUDGE_MODEL
        updated += 1

    analysis["judge_model"] = JUDGE_MODEL
    analysis["reward_version"] = "v7"
    analysis["scoring_mode"] = "ceiling_free"
    ANALYSIS.write_text(json.dumps(analysis, indent=2, ensure_ascii=False) + "\n")

    rows = analysis["tasks"]
    rewards = [r["reward"] for r in rows]
    stats = {
        "n": len(rows),
        "mean_reward": round(statistics.mean(rewards), 4),
        "median_reward": round(statistics.median(rewards), 4),
        "min_reward": round(min(rewards), 4),
        "max_reward": round(max(rewards), 4),
        "steps_total": sum(r["steps"] for r in rows),
        "tool_calls_total": sum(r["tool_calls"] for r in rows),
        "hours": round(sum(r["duration_sec"] for r in rows) / 3600, 1),
        "input_tokens": sum(r["input_tokens"] for r in rows),
        "output_tokens": sum(r["output_tokens"] for r in rows),
        "report_kb": round(sum(r["report_bytes"] for r in rows) / 1024),
        "r_steps": round(pearson([r["steps"] for r in rows], rewards), 3),
        "r_tools": round(pearson([r["tool_calls"] for r in rows], rewards), 3),
        "r_errors": round(pearson([r["error_events"] for r in rows], rewards), 3),
        "r_report": round(pearson([r["report_bytes"] for r in rows], rewards), 3),
    }
    analysis["summary"] = stats
    ANALYSIS.write_text(json.dumps(analysis, indent=2, ensure_ascii=False) + "\n")

    pd_rows = [r for r in rows if r["positive_success"]]
    open_rows = [r for r in rows if r["calibrated_open_success"]]
    stats["partial_mean_reward"] = round(statistics.mean([r["reward"] for r in pd_rows]), 3) if pd_rows else None
    stats["open_mean_reward"] = round(statistics.mean([r["reward"] for r in open_rows]), 3) if open_rows else None
    stats["partial_mean_steps"] = round(statistics.mean([r["steps"] for r in pd_rows])) if pd_rows else None
    stats["open_mean_steps"] = round(statistics.mean([r["steps"] for r in open_rows])) if open_rows else None
    analysis["summary"] = stats
    ANALYSIS.write_text(json.dumps(analysis, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"updated": updated, **stats}, indent=2))
    print(f"wrote {ANALYSIS}")


if __name__ == "__main__":
    main()
