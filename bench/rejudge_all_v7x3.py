#!/usr/bin/env python3
"""Re-judge every saved frontier trial with the ceiling-free v7 reward.

This does not re-run any agent. It feeds the saved `/app` artifact tree to
`verify.run` with the FreeHand judge and writes a fresh score breakdown per
task. Results are resumable: a task with a valid 3-sample v7 breakdown is
skipped.

Usage:
    set -a; source ~/.config/harbor/doubao.env; set +a
    python3 bench/rejudge_all_v7x3.py --workers 4
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "results" / "rejudge-v7x3"


@dataclass(frozen=True)
class Job:
    run: str
    task: str
    trial: Path
    app: Path


def resolve_task_dir(label: str) -> str:
    """Map a possibly truncated task label to the real task directory."""
    matches = [
        child for child in ROOT.iterdir()
        if child.is_dir()
        and child.name.startswith(label)
        and (child / "tests").is_dir()
    ]
    if len(matches) != 1:
        raise SystemExit(f"cannot resolve task directory {label}: {matches}")
    return matches[0].name


def step5_jobs() -> list[Job]:
    analysis = json.loads((ROOT / "docs/assets/trajectory-analysis.json").read_text())
    jobs = []
    for row in analysis["tasks"]:
        score_file = Path(row["score_file"])
        trial = ROOT / score_file.parents[1]
        # Some analysis labels are truncated to fit a table cell (e.g.
        # "deucravacitini" instead of "deucravacitinib").  Resolve the real
        # task directory by prefix so the verifier and its tests are found.
        task = resolve_task_dir(row["task"])
        jobs.append(Job("step5", task, trial, trial / "artifacts" / "app"))
    return jobs


def doubao_jobs() -> list[Job]:
    """Discover the newest report-bearing trial for every Doubao task.

    The original partial JSON only covered the first 11 trials.  The remaining
    tasks were produced by follow-up jobs, so scan the job tree instead of
    trusting a stale result table.  A trial without a non-trivial report is
    skipped: it cannot be graded as a closed chain anyway.
    """
    latest: dict[str, tuple[float, Path]] = {}
    pattern = "frontier-codex-doubao-seed-evolving-v6-*/*/artifacts/app/proof/report.md"
    for report in (ROOT / "jobs").glob(pattern):
        try:
            if report.stat().st_size < 1000:
                continue
        except OSError:
            continue
        trial = report.parents[3]
        task = resolve_task_dir(trial.name.split("__", 1)[0])
        mtime = report.stat().st_mtime
        if task not in latest or mtime > latest[task][0]:
            latest[task] = (mtime, trial)
    jobs = [
        Job("doubao", task, trial, trial / "artifacts" / "app")
        for task, (_, trial) in sorted(latest.items())
    ]
    if not jobs:
        raise SystemExit("no report-bearing Doubao trials found under jobs/")
    return jobs


def is_complete(out_dir: Path, samples: int) -> bool:
    path = out_dir / "verifier" / "score_breakdown.json"
    if not path.is_file():
        return False
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError):
        return False
    return (
        data.get("reward_version") == "v7"
        and data.get("scoring_mode") == "ceiling_free"
        and int(data.get("judge", {}).get("samples_returned", 0)) >= samples
    )


def stage_agent_snapshot(job: Job, out_dir: Path) -> None:
    """Copy the harness trajectory snapshot into the verifier's logs dir.

    Harbor treats `/logs/agent/trajectory.json` as authoritative because the
    agent cannot rewrite it, while `proof/trajectory.json` inside the
    submission tree is agent-writable.  When re-judging offline we recreate
    that layout.  Trials cut off during collection may only have `codex.txt`;
    convert it so the judge still sees the evidence.
    """
    src_dir = job.trial / "agent"
    dst_dir = out_dir / "agent"
    dst_dir.mkdir(parents=True, exist_ok=True)
    raw = src_dir / "trajectory.json"
    dst = dst_dir / "trajectory.json"
    if raw.is_file() and raw.stat().st_size > 0:
        shutil.copy2(raw, dst)
        return
    codex = src_dir / "codex.txt"
    if not codex.is_file():
        return
    if dst.is_file() and dst.stat().st_mtime >= codex.stat().st_mtime:
        return
    sys.path.insert(0, str(ROOT / "bench"))
    from codex_to_atif import convert

    dst.write_text(json.dumps(convert(codex), ensure_ascii=False), encoding="utf-8")


def run_one(job: Job, out_root: Path, samples: int) -> dict:
    # verify.run resolves --logs relative to the task's tests/ directory.
    # Always pass absolute paths, otherwise results land inside the task tree
    # instead of the shared output directory.
    out_dir = (out_root / job.run / job.task).resolve()
    if is_complete(out_dir, samples):
        return {"run": job.run, "task": job.task, "status": "skipped"}

    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "run.log"
    tests = ROOT / job.task / "tests"
    if not tests.is_dir():
        return {"run": job.run, "task": job.task, "status": "missing-tests"}

    stage_agent_snapshot(job, out_dir)

    env = os.environ.copy()
    env["JUDGE_SAMPLES"] = str(samples)
    env.setdefault("JUDGE_MODE", "freehand")
    started = time.time()
    with log_path.open("w") as log:
        proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "verify.run",
                "--workspace",
                str(job.app.resolve()),
                "--logs",
                str(out_dir),
                "--tests",
                ".",
            ],
            cwd=str(tests),
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    elapsed = round(time.time() - started, 1)
    complete = is_complete(out_dir, samples)
    status = {
        "run": job.run,
        "task": job.task,
        "trial": job.trial.name,
        "status": "ok" if proc.returncode == 0 and complete else "incomplete",
        "returncode": proc.returncode,
        "elapsed_sec": elapsed,
        "complete": complete,
    }
    (out_dir / "status.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
    return status


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--samples", type=int, default=3)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--only", default="", help="comma-separated task prefixes")
    parser.add_argument("--runs", default="", help="comma-separated run names (step5,doubao)")
    args = parser.parse_args()

    if not os.environ.get("JUDGE_API_KEY"):
        raise SystemExit("JUDGE_API_KEY is not set; source ~/.config/harbor/doubao.env first")
    if shutil.which("freehand") is None:
        raise SystemExit("freehand is not on PATH")

    jobs = step5_jobs() + doubao_jobs()
    if args.runs:
        runs = {part.strip() for part in args.runs.split(",") if part.strip()}
        jobs = [job for job in jobs if job.run in runs]
    if args.only:
        prefixes = tuple(part.strip() for part in args.only.split(",") if part.strip())
        jobs = [job for job in jobs if job.task.startswith(prefixes)]

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"rejudging {len(jobs)} trials, {args.samples} samples, {args.workers} workers")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_one, job, args.out, args.samples): job for job in jobs}
        for future in concurrent.futures.as_completed(futures):
            job = futures[future]
            try:
                status = future.result()
            except Exception as exc:  # noqa: BLE001 - report, keep other jobs running
                status = {"run": job.run, "task": job.task, "status": f"exception: {exc}"}
            results.append(status)
            print(json.dumps(status, ensure_ascii=False), flush=True)

    summary = {
        "samples": args.samples,
        "jobs": results,
        "n_ok": sum(1 for row in results if row["status"] in {"ok", "skipped"}),
        "n_error": sum(1 for row in results if row["status"] not in {"ok", "skipped"}),
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({"n_ok": summary["n_ok"], "n_error": summary["n_error"]}, indent=2))
    return 0 if summary["n_error"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
