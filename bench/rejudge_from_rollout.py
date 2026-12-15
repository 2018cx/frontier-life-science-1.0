#!/usr/bin/env python3
"""Re-judge a published rollout with the shipped FreeHand Reward v7 verifier.

The rollouts/ bundles use a flat layout (trajectory.json, report.md, code/),
while verify.run expects a Harbor workspace (proof/, analysis/) plus a harness
trajectory under <logs>/agent/. This script rebuilds that layout in a temp
staging dir and invokes the same per-task tests/verify/run.py used online, so
anyone can reproduce a score_breakdown.json from a published rollout alone.

Judge credentials are read from the environment, never from the repository:
  JUDGE_API_KEY, JUDGE_BASE_URL, JUDGE_MODEL (and optional JUDGE_EFFORT,
  JUDGE_SAMPLES, JUDGE_FREEHAND_TIMEOUT). Use --no-judge for the deterministic
gates only (reward stays 0 without the LLM dimension scores).

Examples:
  # one rollout, no LLM (deterministic delivery/source gates only)
  python3 bench/rejudge_from_rollout.py \\
      --rollout rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8 --no-judge

  # every published doubao rollout, full FreeHand judging via an OpenAI-compatible
  # endpoint serving doubao-seed-evolving
  export JUDGE_API_KEY=... JUDGE_MODEL=doubao-seed-evolving \\
         JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
  python3 bench/rejudge_from_rollout.py --rollouts rollouts/doubao \
      --out results/rejudge-from-rollout
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def resolve_task_dir(label: str) -> Path:
    matches = [
        p for p in ROOT.iterdir()
        if p.is_dir() and (p / "tests").is_dir() and p.name.startswith(label)
    ]
    if len(matches) != 1:
        raise SystemExit(f"cannot resolve task dir for {label!r}: {matches}")
    return matches[0]


def stage_rollout(rollout: Path, work: Path, out_dir: Path) -> Path:
    """Rebuild the Harbor layout.

    The writable submission (proof/, analysis/) goes in a temp workspace, but
    the authoritative harness trajectory must live under the persistent
    --logs directory at <logs>/agent/trajectory.json: verify.run reads it from
    there for the critical trajectory_present gate (the same layout
    rejudge_all_v7x3.py stages into out_dir/agent). Returning only the app path
    is enough because --logs is passed separately as the persistent out_dir.
    """
    app = work / "app"
    (app / "proof").mkdir(parents=True)
    (app / "analysis").mkdir(parents=True)
    agent_dir = out_dir / "agent"
    agent_dir.mkdir(parents=True, exist_ok=True)
    traj = rollout / "trajectory.json"
    if not traj.is_file():
        raise SystemExit(f"{rollout}: missing trajectory.json")
    shutil.copy2(traj, agent_dir / "trajectory.json")
    report = rollout / "report.md"
    if report.is_file():
        shutil.copy2(report, app / "proof" / "report.md")
    code = rollout / "code"
    if code.is_dir():
        shutil.copytree(code, app / "analysis", dirs_exist_ok=True)
    return app


def judge_one(rollout: Path, out_root: Path, no_judge: bool) -> dict:
    label = rollout.name.split("__", 1)[0]
    task_dir = resolve_task_dir(label)
    tests = task_dir / "tests"
    out_dir = (out_root / task_dir.name).resolve()
    bd = out_dir / "verifier" / "score_breakdown.json"
    if bd.is_file() and not no_judge:
        try:
            data = json.loads(bd.read_text())
            if int(data.get("judge", {}).get("samples_returned", 0)) >= 1:
                return {"task": task_dir.name, "status": "skipped"}
        except (OSError, ValueError):
            pass
    out_dir.mkdir(parents=True, exist_ok=True)
    started = time.time()
    with tempfile.TemporaryDirectory(prefix="rejudge-") as tmp:
        app = stage_rollout(rollout, Path(tmp), out_dir)
        cmd = [sys.executable, "-m", "verify.run",
               "--workspace", str(app), "--logs", str(out_dir),
               "--tests", "."]
        if no_judge:
            cmd.append("--no-judge")
        proc = subprocess.run(cmd, cwd=str(tests), text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              check=False)
    (out_dir / "run.log").write_text(proc.stdout)
    ok = proc.returncode == 0 and bd.is_file()
    return {
        "task": task_dir.name,
        "rollout": rollout.name,
        "status": "ok" if ok else "incomplete",
        "returncode": proc.returncode,
        "elapsed_sec": round(time.time() - started, 1),
        "breakdown": str(bd) if bd.is_file() else None,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--rollout", type=Path, help="one rollout directory")
    src.add_argument("--rollouts", type=Path, help="directory of rollout dirs")
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "rejudge-from-rollout")
    ap.add_argument("--no-judge", action="store_true")
    args = ap.parse_args()

    if args.rollout:
        rollouts = [args.rollout]
    else:
        rollouts = sorted(p for p in args.rollouts.iterdir() if p.is_dir())
    if not args.no_judge and not os.environ.get("JUDGE_API_KEY"):
        raise SystemExit("JUDGE_API_KEY is not set; export judge credentials or pass --no-judge")

    results = []
    for rollout in rollouts:
        row = judge_one(rollout, args.out, args.no_judge)
        results.append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    n_ok = sum(1 for r in results if r["status"] in {"ok", "skipped"})
    print(json.dumps({"n": len(results), "n_ok": n_ok, "n_error": len(results) - n_ok}, indent=2))
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())

