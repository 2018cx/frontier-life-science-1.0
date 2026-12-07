#!/usr/bin/env python3
"""Re-score existing judge outputs with the v2 task-conditioned reward.

This does not re-run the LLM judge.  It reads the judge's four dimension
scores and three link verdicts, then applies reward.py.  The point is to audit
the reward semantics independently of judge stochasticity.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "01-ipf-tnik-rentosertib" / "tests"))
from verify import reward  # noqa: E402

JOBS = ROOT / "jobs" / "frontier-codex-step5-v5"

# The retained v2-only breakdowns for these three tasks do not carry the old
# weighted score. Keep the legacy values published in the first re-scoring.
LEGACY_OVERRIDES: dict[str, float] = {
    "05-asthma-il4r-dupilumab": 0.70,
    "07-osteoarthritis-ctss-riluzole": 0.82,
    "10-covid-parp1-cvl218": 0.85,
}

# 05/07/10 were re-evaluated offline. Point these at the retained
# score_breakdown.json files when reproducing; leave unset when the job tree
# already contains them.
OFFLINE: dict[str, Path] = {}
for _task_id, _env in {
    "05-asthma-il4r-dupilumab": "REWARD_V2_05",
    "07-osteoarthritis-ctss-riluzole": "REWARD_V2_07",
    "10-covid-parp1-cvl218": "REWARD_V2_10",
}.items():
    _value = os.environ.get(_env)
    if _value:
        OFFLINE[_task_id] = Path(_value)


def find_trial(task_id: str) -> Path | None:
    if not JOBS.is_dir():
        return None
    for path in sorted(JOBS.iterdir()):
        if not path.is_dir():
            continue
        result = path / "verifier" / "score_breakdown.json"
        if not result.is_file():
            continue
        try:
            data = json.loads(result.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if (data.get("task") or {}).get("id") == task_id:
            return path
    for path in sorted(JOBS.iterdir()):
        if path.is_dir() and path.name.startswith(task_id + "__"):
            return path
    return None


def result_path(task_id: str) -> Path | None:
    if task_id in OFFLINE and OFFLINE[task_id].is_file():
        return OFFLINE[task_id]
    trial = find_trial(task_id)
    if trial is None:
        return None
    p = trial / "verifier" / "score_breakdown.json"
    return p if p.is_file() else None


def source_label(path: Path) -> str:
    """Keep machine-readable provenance relative to the repository."""
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def main() -> int:
    rows = []
    for task_id in reward.TASK_PROFILES:
        path = result_path(task_id)
        if path is None:
            print(f"missing result: {task_id}", file=sys.stderr)
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        judge = data.get("judge") or {}
        dims = judge.get("dimensions") or {}
        verdicts = judge.get("verdicts") or {}
        metrics = data.get("gate_metrics") or {}
        gates = data.get("gates") or {}
        hard = [k for k, v in (judge.get("hard_gates") or {}).items() if v.get("triggered")]
        r = reward.compute(
            task_id=task_id,
            dimensions=dims,
            verdicts=verdicts,
            gates=gates,
            metrics=metrics,
            hard_gate_fired=hard,
            critical_failed=False,
            judge_skipped=False,
            success_threshold=0.80,
        )
        row = {
            "task_id": task_id,
            "source": source_label(path),
            "legacy_reward": LEGACY_OVERRIDES.get(task_id, data.get("legacy_reward", data.get("reward"))),
            "reward": r["reward"],
            "task_type": r["task_type"],
            "scientific_truth": r["scientific_truth"],
            "evidence_ceiling": r["evidence_ceiling"],
            "expected_verdicts": r["expected_verdicts"],
            "actual_verdicts": verdicts,
            "verdict_score": r["verdict_score"],
            "evidence_score": r["evidence_score"],
            "calibration_score": r["calibration_score"],
            "process_score": r["process_score"],
            "delivery": r["delivery"],
            "positive_success": r["positive_success"],
            "calibrated_negative_success": r["calibrated_negative_success"],
            "dimensions": {k: v.get("score") for k, v in dims.items()},
            "hard_gates": hard,
        }
        rows.append(row)
        trial = find_trial(task_id)
        if trial is not None:
            v2dir = trial / "verifier_v2"
            v2dir.mkdir(exist_ok=True)
            reward_payload = {
                "reward": row["reward"],
                "reward_version": "v2",
                "legacy_reward": row["legacy_reward"],
                "success": row["positive_success"],
                "positive_success": row["positive_success"],
                "calibrated_negative_success": row["calibrated_negative_success"],
                "full_chain_verdict": row["actual_verdicts"].get("full_chain"),
                "task_type": row["task_type"],
                "scientific_truth": row["scientific_truth"],
                "evidence_ceiling": row["evidence_ceiling"],
                "verdict_score": row["verdict_score"],
                "evidence_score": row["evidence_score"],
                "calibration_score": row["calibration_score"],
                "process_score": row["process_score"],
                "expected_verdicts": row["expected_verdicts"],
                "actual_verdicts": row["actual_verdicts"],
                "verdict_match": r["verdict_match"],
            }
            for dim, score in row["dimensions"].items():
                reward_payload[f"dim_{dim}"] = score
            (v2dir / "reward.json").write_text(
                json.dumps(reward_payload, indent=2, ensure_ascii=False), encoding="utf-8"
            )
            (v2dir / "reward.txt").write_text(str(row["reward"]), encoding="utf-8")
            breakdown = {
                "reward": row["reward"],
                "reward_version": "v2",
                "legacy_reward": row["legacy_reward"],
                "success": row["positive_success"],
                "positive_success": row["positive_success"],
                "calibrated_negative_success": row["calibrated_negative_success"],
                "full_chain_verdict": row["actual_verdicts"].get("full_chain"),
                "source": row["source"],
                "generated_by": "bench/reward_v2_eval.py",
                "task": {"id": task_id},
                "reward_details": r,
                "gates": gates,
                "gate_metrics": metrics,
                "judge": {
                    "dimensions": dims,
                    "verdicts": verdicts,
                    "hard_gates": judge.get("hard_gates") or {},
                },
            }
            (v2dir / "score_breakdown.json").write_text(
                json.dumps(breakdown, indent=2, ensure_ascii=False), encoding="utf-8"
            )
        print(
            f"{task_id:48s} legacy={row['legacy_reward']:.2f} v2={row['reward']:.3f} "
            f"type={row['task_type']:24s} verdict={row['verdict_score']:.2f} "
            f"ev={row['evidence_score']:.2f} cal={row['calibration_score']:.2f} "
            f"proc={row['process_score']:.2f} pos={row['positive_success']} neg={row['calibrated_negative_success']}"
        )

    expected = len(reward.TASK_PROFILES)
    if len(rows) != expected:
        print(
            f"only {len(rows)}/{expected} task results found; "
            "jobs/ is not tracked, so point REWARD_V2_05/07/10 at retained breakdowns "
            "or restore the job tree before re-scoring",
            file=sys.stderr,
        )
        return 1

    out = ROOT / "docs" / "reward-v2-results.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"version": "v2", "rows": rows}, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nwrote {out} ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
