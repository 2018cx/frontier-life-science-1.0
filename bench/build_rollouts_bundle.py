#!/usr/bin/env python3
"""Assemble the published rollout bundle: one directory per task-run with the
model's trajectory, its report and the analysis scripts it wrote.

Raw data the agent downloaded (62 GB under jobs/) is deliberately excluded; only
the trajectory, the report and the code that produced the numbers are shipped,
so every reported figure stays traceable.
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path("results/rejudge-doubao-v8")
OUT = ROOT / "rollouts"
CODE = {".py", ".sh", ".r", ".R", ".ipynb", ".jl", ".cpp", ".cc", ".c"}
MAX_CODE_BYTES = 2_000_000
MAX_CODE_PER_TRIAL = 3_000_000
# Vendored dependency trees an agent may have unpacked into its workspace; they
# are not the agent's own analysis code.
VENDOR = {"env", "site-packages", "pkgs", "miniforge", "mamba", "node_modules",
          ".venv", "dist-packages", "venv", "lightdock_src"}


def trial_from_breakdown(path: Path) -> Path | None:
    data = json.loads(path.read_text())
    detail = ((data.get("gates") or {}).get("trajectory_present") or {}).get("detail", "")
    if "jobs/" in detail:
        head = detail.split(" bytes=")[0]
        idx = head.find("jobs/")
        return ROOT / head[idx:]
    return None


# Public data mirrors (DepMap, CTRP) hand out presigned S3 URLs that carry a
# read-only access-key id. It is not a credential of ours, but publishing an
# AKIA string is noise for every secret scanner, so redact the id in place.
AKIA = re.compile(r"AKIA[0-9A-Z]{12,}")


def redact(path: Path) -> int:
    if path.suffix != ".json":
        return 0
    text = path.read_text(errors="replace")
    new, n = AKIA.subn("AKIA_REDACTED", text)
    if n:
        path.write_text(new)
    return n


def main() -> None:
    rows = []
    for run in ("doubao", "step5"):
        for task_dir in sorted((SRC / run).iterdir()):
            bd = task_dir / "verifier" / "score_breakdown.json"
            if not bd.is_file():
                continue
            trial_file = trial_from_breakdown(bd)
            if trial_file is None:
                # Task 20's own trajectory was never collected; the rejudge stage
                # rebuilt one, and only the report survived in the trial directory.
                trial = ROOT / "jobs" / "frontier-codex-doubao-seed-evolving-v6-rollout-rest" / "20-gerd-atp4a-omeprazole__GEqPf9v"
            else:
                trial = trial_file.parents[3]
            dest = OUT / run / trial.name
            dest.mkdir(parents=True, exist_ok=True)
            traj = trial / "agent" / "trajectory.json"
            staged = task_dir / "agent" / "trajectory.json"
            note = None
            if traj.is_file():
                shutil.copy2(traj, dest / "trajectory.json")
                origin = "agent/trajectory.json"
            elif staged.is_file():
                shutil.copy2(staged, dest / "trajectory.json")
                origin = "rebuilt from agent/codex.txt"
                note = "trajectory rebuilt from the codex log; the run's own trajectory.json was not collected"
            else:
                origin = None
            rep = trial / "artifacts" / "app" / "proof" / "report.md"
            if rep.is_file():
                shutil.copy2(rep, dest / "report.md")
            code_n, code_b, skipped = 0, 0, []
            analysis = trial / "artifacts" / "app" / "analysis"
            if analysis.is_dir():
                for p in analysis.rglob("*"):
                    if not p.is_file() or p.suffix not in CODE:
                        continue
                    if VENDOR & set(p.relative_to(analysis).parts):
                        continue
                    if code_b + p.stat().st_size > MAX_CODE_PER_TRIAL:
                        skipped.append(str(p.relative_to(analysis)))
                        continue
                    size = p.stat().st_size
                    if size > MAX_CODE_BYTES:
                        skipped.append(str(p.relative_to(analysis)))
                        continue
                    target = dest / "code" / p.relative_to(analysis)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(p, target)
                    code_n += 1
                    code_b += size
            redactions = sum(redact(f) for f in dest.rglob("*.json"))
            bd_json = json.loads(bd.read_text())
            rows.append({
                "run": "doubao-seed-evolving" if run == "doubao" else "step-5",
                "task": (bd_json.get("task") or {}).get("id") if isinstance(bd_json.get("task"), dict) else task_dir.name,
                "trial": trial.name,
                "reward": bd_json.get("reward"),
                "dims": [bd_json.get(k) for k in ("dim_disease_target_evidence", "dim_drug_target_evidence",
                                                  "dim_method_validity", "dim_scientific_honesty")],
                "full_chain": bd_json.get("full_chain_verdict"),
                "trajectory": origin,
                "report_bytes": rep.stat().st_size if rep.is_file() else 0,
                "code_files": code_n,
                "code_bytes": code_b,
                "skipped_oversized": skipped,
                "note": note,
                "redacted_akia": redactions,
            })
    (OUT / "INDEX.json").write_text(json.dumps({
        "protocol": "Published rollouts for the Frontier-Life-Science benchmark, one directory per task-run.",
        "contents": "trajectory.json (the model's full step log), report.md (its submitted report), code/ (the analysis scripts it wrote). Downloaded raw data is excluded.",
        "runs": rows,
    }, ensure_ascii=False, indent=1) + "\n")
    total = sum(f.stat().st_size for f in OUT.rglob("*") if f.is_file())
    print(f"{len(rows)} runs, {sum(1 for r in rows if r['trajectory'])} trajectories, {total/1e6:.1f} MB")
    for r in rows:
        if r["skipped_oversized"]:
            print("skipped oversized:", r["task"], r["skipped_oversized"])


if __name__ == "__main__":
    main()
