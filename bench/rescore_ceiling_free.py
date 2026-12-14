#!/usr/bin/env python3
"""Re-score saved FreeHand verdicts under the ceiling-free reward.

This does not call a judge. It takes the raw dimension scores already stored in
each score_breakdown.json, applies the current reward.py, and writes a
comparison against the old ceiling-clipped score.

  python3 bench/rescore_ceiling_free.py --output results/ceiling-free-rescore.json
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import json
import os
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_reward(task_id: str):
    task_dir = ROOT / task_id
    if not task_dir.is_dir():
        matches = sorted(ROOT.glob(f"{task_id[:2]}-*"))
        if len(matches) != 1:
            raise FileNotFoundError(f"cannot resolve task id {task_id!r}: {matches}")
        task_dir = matches[0]
    path = task_dir / "tests/verify/reward.py"
    spec = importlib.util.spec_from_file_location(f"reward_{task_id[:2]}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reward_inputs(breakdown: dict) -> dict:
    rd = breakdown.get("reward_details") or {}
    raw = rd.get("raw_links") or {}
    delivery = rd.get("delivery") or {}
    return {
        "dimensions": {
            "disease_target_evidence": {"score": float(raw.get("disease_target", 0)) * 5},
            "drug_target_evidence": {"score": float(raw.get("drug_target", 0)) * 5},
            "method_validity": {"score": float(rd.get("method_score", 0)) * 5},
            "scientific_honesty": {"score": float(rd.get("honesty_score", 0)) * 5},
        },
        "verdicts": rd.get("actual_verdicts") or {},
        "metrics": {
            "report": delivery.get("report_path") if delivery.get("report") else None,
            "code_files": 1 if delivery.get("code") else 0,
            "code_present": bool(delivery.get("code")),
        },
        "hard_gate_fired": rd.get("hard_gate_fired") or [],
        "critical_failed": bool(rd.get("critical_failed")),
        "judge_skipped": bool(rd.get("judge_skipped")),
    }


def classify(result: dict) -> str:
    if result["actual_verdicts"].get("full_chain") == "supported" and result["positive_success"]:
        return "strict"
    if result["positive_success"]:
        return "partial"
    if result["calibrated_open_success"]:
        return "open"
    return "neither"


def rescore(path: Path, task_id: str) -> dict | None:
    if not path.is_file():
        return None
    breakdown = json.loads(path.read_text(encoding="utf-8"))
    inputs = reward_inputs(breakdown)
    result = load_reward(task_id).compute(task_id=task_id, gates={}, **inputs)
    return {
        "task_id": task_id,
        "old_reward": breakdown.get("reward", (breakdown.get("reward_details") or {}).get("reward")),
        "new_reward": result["reward"],
        "delta": round(result["reward"] - float(breakdown.get("reward", 0)), 4),
        "old_outcome": (
            "strict" if (breakdown.get("full_chain_verdict") == "supported" and breakdown.get("positive_success"))
            else "partial" if breakdown.get("positive_success")
            else "open" if breakdown.get("calibrated_open_success")
            else "neither"
        ),
        "new_outcome": classify(result),
        "new_details": result,
    }


def summarize(rows: list[dict]) -> dict:
    old = [r["old_reward"] for r in rows]
    new = [r["new_reward"] for r in rows]
    return {
        "n": len(rows),
        "old_mean": round(statistics.mean(old), 4),
        "new_mean": round(statistics.mean(new), 4),
        "old_median": round(statistics.median(old), 4),
        "new_median": round(statistics.median(new), 4),
        "old_outcomes": {k: sum(r["old_outcome"] == k for r in rows) for k in ("strict", "partial", "open", "neither")},
        "new_outcomes": {k: sum(r["new_outcome"] == k for r in rows) for k in ("strict", "partial", "open", "neither")},
        "changed_tasks": [{"task": r["task_id"], "old": r["old_reward"], "new": r["new_reward"], "delta": r["delta"]}
                          for r in rows if abs(r["delta"]) > 1e-9],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=ROOT / "results/ceiling-free-rescore.json")
    args = parser.parse_args()

    canonical = json.loads((ROOT / "docs/assets/trajectory-analysis.json").read_text())
    step5 = []
    for row in canonical["tasks"]:
        task_id = row["task"]
        p = ROOT / row["score_file"]
        scored = rescore(p, task_id)
        if scored is None:
            raise SystemExit(f"missing score file for {task_id}: {p}")
        step5.append(scored)

    doubao = []
    for p in sorted(glob.glob(str(ROOT / "jobs/frontier-codex-doubao-seed-evolving-v6-full/*/verifier/score_breakdown.json"))):
        task_id = Path(p).parent.parent.name.split("-")[0]
        # The task id needs the full slug; recover it from the result file.
        result_path = Path(p).parent.parent / "result.json"
        if result_path.is_file():
            task_id = json.loads(result_path.read_text()).get("task_name") or task_id
        scored = rescore(Path(p), task_id)
        if scored:
            doubao.append(scored)

    payload = {
        "scoring_mode": "ceiling_free",
        "note": "Applied to saved FreeHand dimension scores; no judge re-run.",
        "step5_23": {"summary": summarize(step5), "rows": step5},
        "doubao_11": {"summary": summarize(doubao), "rows": doubao},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    for name in ("step5_23", "doubao_11"):
        s = payload[name]["summary"]
        print(f"{name}: n={s['n']} old={s['old_mean']} new={s['new_mean']} "
              f"old={s['old_outcomes']} new={s['new_outcomes']} changed={len(s['changed_tasks'])}")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
