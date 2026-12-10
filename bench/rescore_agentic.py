#!/usr/bin/env python3
"""Apply reward v6 to agentic-judge v6 verdicts, without a text-judge audit.

python3 bench/rescore_agentic.py --judge-dir judge --output results/v6-agentic.json

Every <judge-dir>/<task>/verdict.json needs its sibling meta.json. The original
workspace must still have the submission hash recorded by judge_agent.py.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from judge_agent import submission_manifest  # noqa: E402


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--judge-dir", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    verdict_paths = sorted(args.judge_dir.glob("*/verdict.json"))
    if not verdict_paths:
        parser.error(f"no */verdict.json under {args.judge_dir}")
    rows = []
    for verdict_path in verdict_paths:
        verdict = json.loads(verdict_path.read_text(encoding="utf-8"))
        meta = json.loads((verdict_path.parent / "meta.json").read_text(encoding="utf-8"))
        task_id = verdict["task_id"]
        if meta.get("judge_version") != "v6" or meta.get("task") != task_id:
            raise ValueError(f"incompatible judge metadata: {verdict_path}")
        workspace = Path(meta["workspace"])
        if submission_manifest(workspace)["sha256"] != meta["submission"]["sha256"]:
            raise ValueError(f"submission changed since judging: {task_id}")
        tests = ROOT / task_id / "tests"
        gates = load_module(tests / "verify/gates.py", f"gates_{task_id[:2]}")
        reward = load_module(tests / "verify/reward.py", f"reward_{task_id[:2]}")
        gate_result = gates.run(workspace, {}, None)
        fired = [key for key, value in verdict["hard_gates"].items() if value.get("triggered")]
        result = reward.compute(
            task_id=task_id, dimensions=verdict["dimensions"], verdicts=verdict["verdicts"],
            gates=gate_result["gates"], metrics=gate_result["metrics"], hard_gate_fired=fired,
            critical_failed=gate_result["critical_failed"], judge_skipped=False,
        )
        rows.append({"task_id": task_id, "reward": result["reward"],
                     "positive_success": result["positive_success"],
                     "calibrated_open_success": result["calibrated_open_success"],
                     "reward_details": result, "verdict": verdict, "judge_meta": meta})
        print(f"{task_id}: R={result['reward']:.4f} positive={result['positive_success']} "
              f"open={result['calibrated_open_success']}")
    payload = {
        "version": "v6-agentic", "tasks": rows,
        "mean_reward": round(sum(row["reward"] for row in rows) / len(rows), 4),
        "established": sum(row["positive_success"] for row in rows),
        "calibrated_open": sum(row["calibrated_open_success"] for row in rows),
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
        print(f"wrote {args.output}")
    else:
        print(json.dumps({k: v for k, v in payload.items() if k != "tasks"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
