#!/usr/bin/env python3
"""Merge the v7x3 scores into the trajectory analysis without touching events."""
from __future__ import annotations

import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = ROOT / "docs/assets/trajectory-analysis.json"
RESULTS = ROOT / "results/frontier-v7x3.json"


def outcome(positive: int, open_success: int, full_chain: str) -> str:
    if positive and full_chain == "supported":
        return "strict"
    if positive:
        return "partial"
    if open_success:
        return "open"
    return "neither"


def main() -> None:
    analysis = json.loads(ANALYSIS.read_text())
    results = json.loads(RESULTS.read_text())
    rows = {row["task"]: row for row in results["tasks"] if row["run"] == "step5"}
    if len(rows) != len(analysis["tasks"]):
        raise SystemExit(f"expected {len(analysis['tasks'])} step5 rows, found {len(rows)}")

    for task in analysis["tasks"]:
        row = rows[task["task"]]
        task["old_reward"] = task.get("reward")
        task["old_positive_success"] = task.get("positive_success")
        task["old_calibrated_open_success"] = task.get("calibrated_open_success")
        task["old_full_chain"] = task.get("full_chain")
        task["reward"] = row["reward"]
        task["positive_success"] = row["positive_success"]
        task["calibrated_open_success"] = row["calibrated_open_success"]
        task["full_chain"] = row["full_chain_verdict"]
        task["links"] = row["raw_links"]
        task["method"] = row["method_score"]
        task["honesty"] = row["honesty_score"]
        task["judge_samples"] = 3
        task["reward_version"] = "v7"
        task["outcome"] = row["outcome"]

    counts = {key: sum(t["outcome"] == key for t in analysis["tasks"])
              for key in ("strict", "partial", "open", "neither")}
    rewards = [t["reward"] for t in analysis["tasks"]]
    aggregate = analysis["aggregate"]
    aggregate["n_positive"] = sum(t["positive_success"] for t in analysis["tasks"])
    aggregate["n_calibrated_open"] = sum(t["calibrated_open_success"] for t in analysis["tasks"])
    aggregate["n_full_chain_supported"] = sum(t["full_chain"] == "supported" for t in analysis["tasks"])
    aggregate["mean_reward"] = statistics.mean(rewards)
    aggregate["median_reward"] = statistics.median(rewards)
    aggregate["outcomes"] = counts
    aggregate["judge_samples"] = 3
    aggregate["reward_version"] = "v7"
    aggregate["scoring_mode"] = "ceiling_free"

    ANALYSIS.write_text(json.dumps(analysis, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"mean": aggregate["mean_reward"], "counts": counts}, indent=2))


if __name__ == "__main__":
    main()
