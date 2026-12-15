#!/usr/bin/env python3
"""Append the dev0.1 extension rollouts (tasks 25-33) to the published bundle.

Companion to build_rollouts_bundle.py. The published 24+23 rollouts under
rollouts/ are untouched; this only adds the nine Doubao extension task-runs
and appends their INDEX.json rows, so the two sets stay separately attributable.

The authoritative trial per task is read from each rejudge status.json (the
raw breakdown provenance points at the rejudge snapshot, not the jobs/ trial).
Vendored dependency trees the agents unpacked (HMMER sources, an mmenv Python
env, lightdock_src, ...) are excluded in addition to the original VENDOR set,
otherwise they consume the 3 MB code cap and crowd out the agent own scripts.
Raw downloaded data is never shipped; only trajectory, report and code are.
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results" / "rejudge-doubao-v8-25-33" / "doubao"
OUT = ROOT / "rollouts" / "doubao"
JOBS = ROOT / "jobs"
CODE = {".py", ".sh", ".r", ".R", ".ipynb", ".jl", ".cpp", ".cc", ".c"}
MAX_CODE_BYTES = 2_000_000
MAX_CODE_PER_TRIAL = 3_000_000
VENDOR = {"env", "site-packages", "pkgs", "miniforge", "mamba", "node_modules",
          ".venv", "dist-packages", "venv", "lightdock_src", "mmenv",
          "hmmer-3.4", "hmmer_arm"}
AKIA = re.compile(r"AKIA[0-9A-Z]{12,}")


def redact(path: Path) -> int:
    if path.suffix != ".json":
        return 0
    text = path.read_text(errors="replace")
    new, n = AKIA.subn("AKIA_REDACTED", text)
    if n:
        path.write_text(new)
    return n


def find_trial(trial_name: str) -> Path:
    hits = list(JOBS.glob(f"frontier-codex-doubao-seed-evolving-v6-25-33*/{trial_name}"))
    if len(hits) != 1:
        raise SystemExit(f"trial {trial_name}: expected 1 hit, got {hits}")
    return hits[0]


def main() -> None:
    index_path = ROOT / "rollouts" / "INDEX.json"
    index = json.loads(index_path.read_text())
    existing = {(r["run"], r["task"]) for r in index["runs"]}
    added = []
    for task_dir in sorted(p for p in SRC.iterdir() if p.is_dir()):
        bd_path = task_dir / "verifier" / "score_breakdown.json"
        status_path = task_dir / "status.json"
        if not bd_path.is_file() or not status_path.is_file():
            continue
        bd = json.loads(bd_path.read_text())
        status = json.loads(status_path.read_text())
        trial = find_trial(status["trial"])
        task_id = (bd.get("task") or {}).get("id", task_dir.name)
        if ("doubao-seed-evolving", task_id) in existing:
            continue
        dest = OUT / trial.name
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
            note = "trajectory rebuilt from the codex log; the run own trajectory.json was not collected"
        else:
            origin = None
        rep = trial / "artifacts" / "app" / "proof" / "report.md"
        if rep.is_file():
            shutil.copy2(rep, dest / "report.md")
        code_n = code_b = 0
        skipped = []
        analysis = trial / "artifacts" / "app" / "analysis"
        if analysis.is_dir():
            for f in analysis.rglob("*"):
                if not f.is_file() or f.suffix not in CODE:
                    continue
                if VENDOR & set(f.relative_to(analysis).parts):
                    continue
                size = f.stat().st_size
                if size > MAX_CODE_BYTES or code_b + size > MAX_CODE_PER_TRIAL:
                    skipped.append(str(f.relative_to(analysis)))
                    continue
                target = dest / "code" / f.relative_to(analysis)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(f, target)
                code_n += 1
                code_b += size
        redactions = sum(redact(f) for f in dest.rglob("*.json"))
        row = {
            "run": "doubao-seed-evolving",
            "task": task_id,
            "trial": trial.name,
            "reward": bd.get("reward"),
            "dims": [bd.get(k) for k in ("dim_disease_target_evidence", "dim_drug_target_evidence",
                                          "dim_method_validity", "dim_scientific_honesty")],
            "full_chain": bd.get("full_chain_verdict"),
            "trajectory": origin,
            "report_bytes": rep.stat().st_size if rep.is_file() else 0,
            "code_files": code_n,
            "code_bytes": code_b,
            "skipped_oversized": skipped,
            "note": note,
            "redacted_akia": redactions,
            "extension": "25-33 (Ark judge endpoint)",
        }
        index["runs"].append(row)
        existing.add(("doubao-seed-evolving", task_id))
        added.append(task_id)
    index_path.write_text(json.dumps(index, ensure_ascii=False, indent=1) + chr(10))
    print("added", len(added), "extension rollouts:", added)
    print("INDEX runs now:", len(index["runs"]))


if __name__ == "__main__":
    main()

