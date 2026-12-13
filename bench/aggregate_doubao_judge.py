#!/usr/bin/env python3
"""Aggregate the Doubao-judge sweep (1 sample) into benchmark tables.

Reads the breakdowns produced by `bench/rejudge_all_v7x3.py` and writes a
JSON/CSV pair plus a paired step5-vs-doubao comparison on the same 23 tasks.

Usage:
    python3 bench/aggregate_doubao_judge.py --dir results/rejudge-doubao-v8
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rejudge_all_v7x3 as sweep  # noqa: E402

ROOT = sweep.ROOT


def outcome(data: dict) -> str:
    if data.get("positive_success") and data.get("full_chain_verdict") == "supported":
        return "strict"
    if data.get("positive_success"):
        return "partial"
    if data.get("calibrated_open_success"):
        return "open"
    return "neither"


def read(path: Path) -> dict:
    data = json.loads(path.read_text())
    judge = data.get("judge", {})
    dims = {
        key: judge.get("dimensions", {}).get(key, {}).get("score")
        for key in (
            "disease_target_evidence",
            "drug_target_evidence",
            "method_validity",
            "scientific_honesty",
        )
    }
    return {
        "reward": float(data.get("reward") or 0.0),
        "outcome": outcome(data),
        "full_chain_verdict": data.get("full_chain_verdict"),
        "positive_success": int(bool(data.get("positive_success"))),
        "calibrated_open_success": int(bool(data.get("calibrated_open_success"))),
        "samples": int(judge.get("samples_returned") or 0),
        "judge_error": data.get("judge_error"),
        "trajectory_commands": (data.get("trajectory") or {}).get("commands"),
        "dims": dims,
    }


def summarize(rows: list[dict]) -> dict:
    rewards = [row["reward"] for row in rows]
    counts = {key: 0 for key in ("strict", "partial", "open", "neither")}
    for row in rows:
        counts[row["outcome"]] += 1
    dims = {}
    for key in ("disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"):
        vals = [row["dims"][key] for row in rows if row["dims"].get(key) is not None]
        dims[key] = round(statistics.mean(vals), 3) if vals else None
    return {
        "n": len(rows),
        "mean_reward": round(statistics.mean(rewards), 4) if rewards else None,
        "median_reward": round(statistics.median(rewards), 4) if rewards else None,
        "min_reward": round(min(rewards), 4) if rewards else None,
        "max_reward": round(max(rewards), 4) if rewards else None,
        "counts": counts,
        "dimension_means": dims,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", type=Path, default=ROOT / "results" / "rejudge-doubao-v8")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "frontier-doubao-judge-v8.json")
    args = parser.parse_args()

    jobs = sweep.step5_jobs() + sweep.doubao_jobs()
    rows, missing = [], []
    for job in jobs:
        path = args.dir / job.run / job.task / "verifier" / "score_breakdown.json"
        if not path.is_file():
            missing.append(f"{job.run}/{job.task}")
            continue
        data = read(path)
        if data["judge_error"]:
            missing.append(f"{job.run}/{job.task} judge_error={data['judge_error']}")
            continue
        rows.append({"run": job.run, "task": job.task, "trial": job.trial.name, **data})

    payload = {
        "protocol": "FreeHand with doubao-seed-evolving, ceiling-free reward v7, 1 sample",
        "missing": missing,
        "step5": summarize([row for row in rows if row["run"] == "step5"]),
        "doubao": summarize([row for row in rows if row["run"] == "doubao"]),
        "tasks": rows,
    }

    step5 = {row["task"]: row for row in rows if row["run"] == "step5"}
    paired = []
    for row in rows:
        if row["run"] != "doubao" or row["task"] not in step5:
            continue
        ref = step5[row["task"]]
        paired.append({
            "task": row["task"],
            "step5_reward": ref["reward"],
            "doubao_reward": row["reward"],
            "delta": round(row["reward"] - ref["reward"], 4),
            "step5_outcome": ref["outcome"],
            "doubao_outcome": row["outcome"],
        })
    payload["paired"] = {
        "n": len(paired),
        "mean_step5": round(statistics.mean([x["step5_reward"] for x in paired]), 4) if paired else None,
        "mean_doubao": round(statistics.mean([x["doubao_reward"] for x in paired]), 4) if paired else None,
        "delta": round(statistics.mean([x["delta"] for x in paired]), 4) if paired else None,
        "wins": sum(1 for x in paired if x["delta"] > 0),
        "losses": sum(1 for x in paired if x["delta"] < 0),
        "ties": sum(1 for x in paired if x["delta"] == 0),
        "tasks": paired,
    }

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
    print(json.dumps({k: v for k, v in payload.items() if k not in ("tasks", "paired")},
                     indent=2, ensure_ascii=False))
    print(json.dumps({k: v for k, v in payload["paired"].items() if k != "tasks"},
                     indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
