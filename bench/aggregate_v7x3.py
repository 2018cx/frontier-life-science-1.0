#!/usr/bin/env python3
"""Aggregate the ceiling-free 3-sample re-judgment into benchmark tables."""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DIR = ROOT / "results" / "rejudge-v7x3"


def outcome(row: dict) -> str:
    if row.get("positive_success") and row.get("full_chain_verdict") == "supported":
        return "strict"
    if row.get("positive_success"):
        return "partial"
    if row.get("calibrated_open_success"):
        return "open"
    return "neither"


def read_breakdown(path: Path) -> dict:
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
        "reward": float(data["reward"]),
        "reward_version": data.get("reward_version"),
        "scoring_mode": data.get("scoring_mode"),
        "full_chain_verdict": data.get("full_chain_verdict"),
        "positive_success": int(bool(data.get("positive_success"))),
        "calibrated_open_success": int(bool(data.get("calibrated_open_success"))),
        "samples": int(judge.get("samples_returned", 0)),
        "dims": dims,
        "method_score": dims.get("method_validity"),
        "honesty_score": dims.get("scientific_honesty"),
        "raw_links": data.get("raw_links", {}),
        "links": data.get("links", {}),
        "gates": data.get("gates", {}),
        "judge_error": data.get("judge_error"),
    }


def jobs() -> list[dict]:
    analysis = json.loads((ROOT / "docs/assets/trajectory-analysis.json").read_text())
    rows = []
    for item in analysis["tasks"]:
        rows.append({
            "run": "step5",
            "task": item["task"],
            "trial": item.get("trial", ""),
            "old_reward": item.get("reward"),
            "old_outcome": outcome({
                "positive_success": item.get("positive_success", 0),
                "calibrated_open_success": item.get("calibrated_open_success", 0),
                "full_chain_verdict": item.get("full_chain"),
            }),
        })
    partial = json.loads(
        (ROOT / "results/frontier-codex-doubao-seed-evolving-v6-partial.json").read_text()
    )
    for item in partial["rows"]:
        rows.append({
            "run": "doubao",
            "task": item["task_name"],
            "trial": item.get("trial", ""),
            "old_reward": item.get("reward"),
            "old_outcome": outcome({
                "positive_success": item.get("positive_success", 0),
                "calibrated_open_success": item.get("calibrated_open_success", 0),
                "full_chain_verdict": item.get("full_chain_verdict"),
            }),
        })
    return rows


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
        "mean_reward": round(statistics.mean(rewards), 4),
        "median_reward": round(statistics.median(rewards), 4),
        "min_reward": round(min(rewards), 4),
        "max_reward": round(max(rewards), 4),
        "counts": counts,
        "shares": {key: round(value / len(rows), 4) for key, value in counts.items()},
        "dimension_means": dims,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--out", type=Path, default=ROOT / "results/frontier-v7x3.json")
    args = parser.parse_args()

    rows = []
    missing = []
    for job in jobs():
        path = args.dir / job["run"] / job["task"] / "verifier" / "score_breakdown.json"
        if not path.is_file():
            missing.append(str(path.relative_to(ROOT)))
            continue
        data = read_breakdown(path)
        if data["samples"] < 3:
            missing.append(f"{path.relative_to(ROOT)} samples={data['samples']}")
            continue
        if data["judge_error"]:
            missing.append(f"{path.relative_to(ROOT)} judge_error={data['judge_error']}")
            continue
        row = {**job, **data}
        row["outcome"] = outcome(row)
        rows.append(row)

    payload = {
        "protocol": "FreeHand, ceiling-free reward v7, 3 samples, min-per-dimension aggregation",
        "missing": missing,
        "step5": summarize([row for row in rows if row["run"] == "step5"]),
        "doubao": summarize([row for row in rows if row["run"] == "doubao"]),
        "tasks": rows,
    }

    paired = []
    step5 = {row["task"]: row for row in rows if row["run"] == "step5"}
    for row in rows:
        if row["run"] != "doubao" or row["task"] not in step5:
            continue
        paired.append({
            "task": row["task"],
            "step5_reward": step5[row["task"]]["reward"],
            "doubao_reward": row["reward"],
            "delta": round(row["reward"] - step5[row["task"]]["reward"], 4),
            "step5_outcome": step5[row["task"]]["outcome"],
            "doubao_outcome": row["outcome"],
        })
    payload["paired"] = {
        "n": len(paired),
        "mean_step5": round(statistics.mean([x["step5_reward"] for x in paired]), 4) if paired else None,
        "mean_doubao": round(statistics.mean([x["doubao_reward"] for x in paired]), 4) if paired else None,
        "delta": round(statistics.mean([x["delta"] for x in paired]), 4) if paired else None,
        "tasks": paired,
    }

    args.out.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    csv_path = args.out.with_suffix(".csv")
    fields = [
        "run", "task", "trial", "reward", "outcome", "full_chain_verdict", "samples",
        "disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty",
        "old_reward", "old_outcome",
    ]
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                **{key: row.get(key) for key in fields if key != "dims"},
                **{key: row["dims"].get(key) for key in (
                    "disease_target_evidence", "drug_target_evidence",
                    "method_validity", "scientific_honesty")},
            })
    print(json.dumps({"out": str(args.out), "rows": len(rows), "missing": len(missing),
                      "step5": payload["step5"], "doubao": payload["doubao"],
                      "paired": {k: v for k, v in payload["paired"].items() if k != "tasks"}},
                     indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
