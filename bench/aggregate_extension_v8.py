#!/usr/bin/env python3
"""Aggregate the dev0.1 extension tasks (25-33) into their own result table.

Kept separate from bench/aggregate_doubao_judge.py on purpose: the published
24-task numbers have their own denominator and their own judge endpoint, and
the extension tasks must not be mixed into them.

The judge is FreeHand with doubao-seed-evolving and the ceiling-free Reward
v7 contract, one sample - the same model and contract as the published run,
but served from the Ark endpoint because the co.air-outer.com gateway stopped
offering doubao-seed-evolving for this account (HTTP 403, 2026-12-14).

Usage:
    python3 bench/aggregate_extension_v8.py --dir results/rejudge-doubao-v8-25-33
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aggregate_doubao_judge as published  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXTENSION = ("25", "26", "27", "28", "29", "30", "31", "32", "33")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", type=Path, default=ROOT / "results" / "rejudge-doubao-v8-25-33")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "frontier-doubao-judge-v8-25-33.json")
    parser.add_argument("--jobs", type=Path, default=ROOT / "jobs")
    parser.add_argument("--note", default="")
    args = parser.parse_args()

    # One row per task. The rejudge output dir holds one breakdown per task,
    # keyed by task id; the jobs/ tree contains several trial attempts per task
    # across the first run and the retry passes, so globbing the jobs would
    # double-count. Deduplicate on the task id and keep the judged snapshot.
    # When a per-task status.json names the authoritative trial (the one
    # rejudge_all_v7x3.py actually graded), record it for traceability.
    rows, missing, seen = [], [], set()
    for task_dir in sorted(args.jobs.glob("frontier-codex-doubao-seed-evolving-v6-25-33*/*")):
        task = task_dir.name.split("__")[0]
        if not task.startswith(EXTENSION) or task in seen:
            continue
        breakdown = args.dir / "doubao" / task / "verifier" / "score_breakdown.json"
        if not breakdown.is_file():
            continue
        data = published.read(breakdown)
        if data["judge_error"]:
            missing.append(f"{task} judge_error={data['judge_error']}")
            continue
        status_file = args.dir / "doubao" / task / "status.json"
        trial_name = ""
        if status_file.is_file():
            try:
                trial_name = json.loads(status_file.read_text()).get("trial", "") or ""
            except (OSError, ValueError):
                trial_name = ""
        seen.add(task)
        rows.append({"run": "doubao", "task": task, "trial": trial_name, **data})

    payload = {
        "protocol": (
            "FreeHand with doubao-seed-evolving (Ark endpoint "
            "ark.cn-beijing.volces.com/api/v3), ceiling-free reward v7, 1 sample"
        ),
        "extension_of": "frontier-doubao-judge-v8.json (24 published tasks)",
        "note": args.note,
        "missing": missing,
        "doubao": published.summarize(rows),
        "tasks": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    fields = [
        "run", "task", "trial", "reward", "outcome", "full_chain_verdict", "samples",
        "disease_target_evidence", "drug_target_evidence", "method_validity",
        "scientific_honesty", "trajectory_commands",
    ]
    with args.out.with_suffix(".csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                **{key: row.get(key) for key in fields if key != "dims"},
                **{key: row["dims"].get(key) for key in (
                    "disease_target_evidence", "drug_target_evidence",
                    "method_validity", "scientific_honesty")},
            })
    print(json.dumps({k: v for k, v in payload.items() if k != "tasks"},
                     indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
