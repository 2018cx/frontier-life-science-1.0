#!/usr/bin/env python3
"""Re-verify a finished Harbor job with the in-container FreeHand judge.

For every trial directory of a job this builds the task's verifier image
(tests/Dockerfile, which installs FreeHand), mounts

  <trial>/artifacts/app -> /app     (the declared artefacts: proof/, analysis/)
  <tmp>/agent          -> /logs     (the harness trajectory snapshot)
  <task>/tests         -> /tests    (rubric, brief, verifier code)

and runs `bash /tests/test.sh` exactly as Harbor does. The reward and the full
score breakdown are copied back into `<trial>/verifier_freehand/`.

The agent phase is not repeated: the same trajectories and artefacts that the
job produced are re-scored, so every task sees one protocol.

Example:
  python3 bench/reverify_job.py --job jobs/frontier-codex-step5-v6 --concurrency 4
"""

from __future__ import annotations

import argparse
import concurrent.futures as futures
import csv
import json
import os
import shutil
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_env(path: Path) -> dict[str, str]:
    env: dict[str, str] = {}
    if not path.is_file():
        return env
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        env[key.strip()] = value.strip().strip('"').strip("'")
    return env


def image_name(task: str) -> str:
    return "fls-verify-" + task.split("-")[0]


def task_root(task: str) -> Path:
    """Harbor truncates long task names in trial dirs (32 characters), so the
    trial prefix can be a prefix of the real task directory."""
    direct = ROOT / task
    if (direct / "tests" / "Dockerfile").is_file():
        return direct
    for candidate in sorted(ROOT.glob(task + "*")):
        if (candidate / "tests" / "Dockerfile").is_file():
            return candidate
    raise FileNotFoundError(f"no task directory matches {task}")


def build_image(task: str) -> tuple[str, str]:
    tag = image_name(task)
    context = task_root(task) / "tests"
    proc = subprocess.run(
        ["docker", "build", "-q", "-t", tag, str(context)],
        capture_output=True, text=True, timeout=1800,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"docker build failed for {task}: {proc.stderr[-800:]}")
    return task, tag


def verify_trial(trial: Path, env: dict[str, str], timeout: int) -> dict:
    task = trial.name.split("__")[0]
    tag = image_name(task)
    root = task_root(task)
    workspace = trial / "artifacts" / "app"
    trajectory = trial / "agent" / "trajectory.json"
    logs = Path(tempfile.mkdtemp(prefix="fh-logs-"))
    started = time.time()
    try:
        (logs / "agent").mkdir(parents=True, exist_ok=True)
        if trajectory.is_file():
            shutil.copy2(trajectory, logs / "agent" / "trajectory.json")
        if not workspace.is_dir():
            return {"task": task, "trial": trial.name, "error": "no artifacts/app",
                    "elapsed_sec": round(time.time() - started, 1)}
        command = [
            "docker", "run", "--rm",
            "-v", f"{workspace}:/app",
            "-v", f"{logs}:/logs",
            "-v", f"{root / 'tests'}:/tests",
            "-e", f"JUDGE_API_KEY={env.get('JUDGE_API_KEY', '')}",
            "-e", f"JUDGE_BASE_URL={env.get('JUDGE_BASE_URL', 'https://co.air-outer.com/v1')}",
            "-e", f"JUDGE_MODEL={env.get('JUDGE_MODEL', 'step-5')}",
            tag, "bash", "/tests/test.sh",
        ]
        proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
        target = trial / "verifier_freehand"
        if target.exists():
            shutil.rmtree(target)
        if (logs / "verifier").is_dir():
            shutil.copytree(logs / "verifier", target)
        reward_path = target / "reward.json"
        reward = None
        if reward_path.is_file():
            reward = json.loads(reward_path.read_text())["reward"]
        return {
            "task": task,
            "trial": trial.name,
            "reward": reward,
            "returncode": proc.returncode,
            "error": "" if proc.returncode == 0 else (proc.stderr or proc.stdout)[-400:],
            "elapsed_sec": round(time.time() - started, 1),
            "log": (proc.stdout or "")[-500:],
        }
    finally:
        shutil.rmtree(logs, ignore_errors=True)


def summarize(job: Path, rows: list[dict]) -> dict:
    valid = [row for row in rows if row.get("reward") is not None]
    rewards = [row["reward"] for row in valid]
    dims: dict[str, list[float]] = {}
    verdicts: dict[str, int] = {}
    for row in valid:
        breakdown = job / row["trial"] / "verifier_freehand" / "score_breakdown.json"
        if not breakdown.is_file():
            continue
        data = json.loads(breakdown.read_text())
        judge = data.get("judge") or {}
        for name, entry in (judge.get("dimensions") or {}).items():
            dims.setdefault(name, []).append(float(entry.get("score", 0)))
        verdict = (judge.get("verdicts") or {}).get("full_chain", "unknown")
        verdicts[verdict] = verdicts.get(verdict, 0) + 1
    return {
        "job": job.name,
        "protocol": "freehand-agentic",
        "n_trials": len(rows),
        "n_valid": len(valid),
        "mean_reward": round(statistics.mean(rewards), 4) if rewards else None,
        "median_reward": round(statistics.median(rewards), 4) if rewards else None,
        "min_reward": round(min(rewards), 4) if rewards else None,
        "max_reward": round(max(rewards), 4) if rewards else None,
        "dimension_means": {k: round(statistics.mean(v), 3) for k, v in dims.items()},
        "full_chain_verdicts": verdicts,
        "rows": rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--job", required=True, type=Path)
    parser.add_argument("--concurrency", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=3600)
    parser.add_argument("--only", default="", help="comma separated task prefixes, e.g. 01,12")
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    job = args.job.resolve()
    env = load_env(ROOT / ".env")
    if not env.get("JUDGE_API_KEY"):
        parser.error("JUDGE_API_KEY missing from .env")
    only = {part.strip() for part in args.only.split(",") if part.strip()}
    trials = sorted(
        path for path in job.iterdir()
        if path.is_dir() and "__" in path.name and (not only or path.name.split("-")[0] in only)
    )
    if not trials:
        parser.error(f"no trial directories under {job}")
    tasks = sorted({trial.name.split("__")[0] for trial in trials})
    print(f"{len(trials)} trials, {len(tasks)} tasks")

    with futures.ThreadPoolExecutor(max_workers=min(4, len(tasks))) as pool:
        for task, tag in pool.map(build_image, tasks):
            print(f"image {tag} <- {task}")

    rows: list[dict] = []
    with futures.ThreadPoolExecutor(max_workers=args.concurrency) as pool:
        pending = {pool.submit(verify_trial, trial, env, args.timeout): trial for trial in trials}
        for future in futures.as_completed(pending):
            trial = pending[future]
            try:
                row = future.result()
            except Exception as exc:  # noqa: BLE001 - report, do not abort the batch
                row = {"task": trial.name.split("__")[0], "trial": trial.name, "error": repr(exc)}
            rows.append(row)
            reward = row.get("reward")
            print(f"{row['trial'][:52]:52s} reward={reward} {row.get('error', '')[:80]}")

    result = summarize(job, rows)
    out = args.out or (ROOT / "results" / f"{job.name}-freehand.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")
    csv_path = out.with_suffix(".csv")
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["task", "trial", "reward", "elapsed_sec", "error"])
        for row in sorted(rows, key=lambda item: item["trial"]):
            writer.writerow([row.get("task"), row.get("trial"), row.get("reward"),
                             row.get("elapsed_sec"), row.get("error", "")])
    print(json.dumps({k: v for k, v in result.items() if k != "rows"}, ensure_ascii=False, indent=1))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
