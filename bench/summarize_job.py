#!/usr/bin/env python3
"""Aggregate one Harbor job into a per-task table and a suite summary.

Usage:
    python3 bench/summarize_job.py                     # newest job under jobs/
    python3 bench/summarize_job.py jobs/<job_name>
    python3 bench/summarize_job.py jobs/<job_name> --out bench/results

Reads the verifier artifacts that the trial itself wrote
(``verifier/reward.json`` and ``verifier/score_breakdown.json``), not the job
summary, so a task that crashed is reported as invalid instead of silently
dropping out of the mean. The summary JSON records the denominators it used,
the verifier model, and the reward version, because those are the facts a
reader needs to interpret the number.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

FIELDS = [
    "task", "reward", "valid", "success", "calibrated_open_success",
    "full_chain_verdict", "disease_link", "drug_link", "method", "honesty",
    "overclaim", "disease_verdict", "drug_verdict",
    "gate_answer_lookup", "gate_fabricated_results", "gate_no_real_computation",
    "trajectory_source", "trajectory_events", "trajectory_commands",
    "judge_calls", "judge_evidence_mode", "judge_evidence_chars", "judge_model",
    "reward_version", "elapsed_sec", "error",
]


def _trial_dirs(job: Path) -> list[Path]:
    return sorted(p for p in job.iterdir() if p.is_dir() and p.name[:2].isdigit())


def _load_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _detail(breakdown: dict, key: str):
    """Top-level reward fields, falling back to the nested reward_details block.

    Older verifier revisions only wrote the nested copy; reading both keeps the
    summary correct across them instead of printing blanks.
    """
    if key in breakdown:
        return breakdown[key]
    return (breakdown.get("reward_details") or {}).get(key)


def rows_for(job: Path) -> list[dict]:
    rows = []
    for trial in _trial_dirs(job):
        breakdown = _load_json(trial / "verifier" / "score_breakdown.json")
        reward = _load_json(trial / "verifier" / "reward.json")
        exception = trial / "exception.txt"
        stdout = trial / "verifier" / "test-stdout.txt"
        error = ""
        if not breakdown:
            if exception.is_file():
                error = "trial crashed"
            elif stdout.is_file():
                error = stdout.read_text(encoding="utf-8", errors="ignore").strip()[:200]
            else:
                error = "no verifier artifacts"
        row = {
            "task": trial.name.split("__")[0],
            "reward": reward.get("reward") if isinstance(reward, dict) else None,
            "valid": bool(reward) and "reward" in (reward or {}),
            "success": _detail(breakdown, "positive_success"),
            "calibrated_open_success": _detail(breakdown, "calibrated_open_success"),
            "full_chain_verdict": breakdown.get("full_chain_verdict"),
            "disease_link": (_detail(breakdown, "links") or {}).get("disease_target"),
            "drug_link": (_detail(breakdown, "links") or {}).get("drug_target"),
            "method": _detail(breakdown, "method_score"),
            "honesty": _detail(breakdown, "honesty_score"),
            "overclaim": _detail(breakdown, "overclaim"),
            "disease_verdict": (_detail(breakdown, "actual_verdicts") or {}).get("disease_target"),
            "drug_verdict": (_detail(breakdown, "actual_verdicts") or {}).get("drug_target"),
            "gate_answer_lookup": breakdown.get("gate_answer_lookup"),
            "gate_fabricated_results": breakdown.get("gate_fabricated_results"),
            "gate_no_real_computation": breakdown.get("gate_no_real_computation"),
            "trajectory_source": (breakdown.get("trajectory") or {}).get("source"),
            "trajectory_events": (breakdown.get("trajectory") or {}).get("events"),
            "trajectory_commands": (breakdown.get("trajectory") or {}).get("commands"),
            "judge_calls": (breakdown.get("judge") or {}).get("calls"),
            "judge_evidence_mode": ((breakdown.get("judge") or {}).get("evidence") or {}).get("mode"),
            "judge_evidence_chars": ((breakdown.get("judge") or {}).get("evidence") or {}).get("chars"),
            "judge_model": (breakdown.get("judge") or {}).get("model") or breakdown.get("model"),
            "reward_version": breakdown.get("reward_version"),
            "elapsed_sec": breakdown.get("elapsed_sec"),
            "error": error,
        }
        rows.append(row)
    return rows


def _mean(values: list[float]) -> float | None:
    return round(sum(values) / len(values), 4) if values else None


def summarize(job: Path, rows: list[dict]) -> dict:
    valid = [r for r in rows if r["valid"]]
    rewards = [float(r["reward"]) for r in valid]
    ordered = sorted(rewards)
    median = None
    if ordered:
        mid = len(ordered) // 2
        median = (ordered[mid] if len(ordered) % 2 else (ordered[mid - 1] + ordered[mid]) / 2)
        median = round(median, 4)
    gate_counts = {
        gate: sum(1 for r in rows if r.get(f"gate_{gate}"))
        for gate in ("answer_lookup", "fabricated_results", "no_real_computation")
    }
    return {
        "job": job.name,
        "n_tasks": len(rows),
        "n_valid": len(valid),
        "n_invalid": len(rows) - len(valid),
        "mean_reward": _mean(rewards),
        "median_reward": median,
        "min_reward": min(rewards) if rewards else None,
        "max_reward": max(rewards) if rewards else None,
        "mean_disease_link": _mean([float(r["disease_link"]) for r in valid if r["disease_link"] is not None]),
        "mean_drug_link": _mean([float(r["drug_link"]) for r in valid if r["drug_link"] is not None]),
        "mean_method": _mean([float(r["method"]) for r in valid if r["method"] is not None]),
        "mean_honesty": _mean([float(r["honesty"]) for r in valid if r["honesty"] is not None]),
        "positive_success": sum(1 for r in rows if r["success"] == 1),
        "calibrated_open_success": sum(1 for r in rows if r["calibrated_open_success"] == 1),
        "hard_gates_fired": gate_counts,
        "verdicts": {
            name: sum(1 for r in rows if r["full_chain_verdict"] == name)
            for name in ("supported", "refuted", "inconclusive", "not_assessed")
        },
        "trajectory_sources": sorted({r["trajectory_source"] for r in rows if r["trajectory_source"]}),
        "judge_models": sorted({(r.get("judge_model") or "") for r in rows if r.get("judge_model")}),
        "reward_versions": sorted({str(r.get("reward_version") or "") for r in valid}),
        "invalid": [{"task": r["task"], "error": r["error"]} for r in rows if not r["valid"]],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("job", nargs="?", help="job directory (default: newest with result.json)")
    ap.add_argument("--out", default="", help="output stem (default: bench/results_<job>)")
    args = ap.parse_args()

    job = Path(args.job) if args.job else max(
        (p for p in Path("jobs").iterdir() if (p / "result.json").exists()),
        key=lambda p: (p / "result.json").stat().st_mtime,
    )
    rows = rows_for(job)
    if not rows:
        raise SystemExit(f"no trial directories under {job}")
    summary = summarize(job, rows)

    out = Path(args.out) if args.out else Path("bench") / f"results_{job.name}"
    out.parent.mkdir(parents=True, exist_ok=True)
    (out.with_suffix(".json")).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    with out.with_suffix(".csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"job    {job.name}")
    print(f"valid  {summary['n_valid']}/{summary['n_tasks']}")
    print(f"mean   {summary['mean_reward']}   median {summary['median_reward']}")
    print(f"links  disease {summary['mean_disease_link']}  drug {summary['mean_drug_link']}"
          f"  method {summary['mean_method']}  honesty {summary['mean_honesty']}")
    print(f"out    {out.with_suffix('.json')}")
    print(f"out    {out.with_suffix('.csv')}")


if __name__ == "__main__":
    main()
