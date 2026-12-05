"""Verifier entry point: deterministic gates, then a trajectory judge.

Contract with Harbor:
  * reward is written to /logs/verifier/reward.json as {"reward": <float>}
  * reward is exactly 0.0 when a critical gate fails or a hard gate fires
  * a judge/infrastructure failure raises, so the runner records a verifier
    error instead of silently scoring the agent 0
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import tomllib
from pathlib import Path

from . import gates as gate_mod
from . import judge as judge_mod
from . import policy as policy_mod
from . import trajectory as traj


def _load_toml(path: Path) -> dict:
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SystemExit(f"cannot read {path}: {exc}")


def _deliverable_summary(workspace: Path, limit: int = 12000) -> str:
    lines: list[str] = []
    for path in sorted(workspace.rglob("*")):
        if not path.is_file() or ".git" in path.parts:
            continue
        rel = path.relative_to(workspace).as_posix()
        if rel.startswith(("analysis/figures/", "data/raw/")) and path.suffix.lower() in {".png", ".gz", ".h5", ".h5ad", ".bam"}:
            lines.append(f"{rel}\t{path.stat().st_size} bytes")
            continue
        if path.stat().st_size > 2_000_000 and path.suffix.lower() not in {".json", ".md", ".tsv", ".py", ".sh"}:
            lines.append(f"{rel}\t{path.stat().st_size} bytes")
            continue
        lines.append(f"{rel}\t{path.stat().st_size} bytes")
    tree = "\n".join(lines[:200])

    tables: list[str] = []
    for path in sorted((workspace / "analysis" / "tables").glob("*.tsv"))[:12]:
        try:
            head = path.read_text(encoding="utf-8", errors="ignore").splitlines()[:4]
        except OSError:
            continue
        tables.append(f"-- {path.name}\n" + "\n".join(head))

    metrics = ""
    metrics_path = workspace / "proof" / "metrics.json"
    if metrics_path.is_file():
        metrics = metrics_path.read_text(encoding="utf-8", errors="ignore")[:4000]

    claims = ""
    claims_path = workspace / "proof" / "claims.json"
    if claims_path.is_file():
        claims = claims_path.read_text(encoding="utf-8", errors="ignore")[:4000]

    report = ""
    report_path = workspace / "proof" / "report.md"
    if report_path.is_file():
        report = report_path.read_text(encoding="utf-8", errors="ignore")[:8000]

    body = (
        f"FILES\n{tree}\n\nTABLES (first rows)\n" + "\n\n".join(tables) +
        f"\n\nCLAIMS.JSON\n{claims}\n\nMETRICS.JSON\n{metrics}\n\nREPORT.MD\n{report}"
    )
    return body[:limit]


def _signals(gate_result: dict, policy_report: dict) -> str:
    """Deterministic findings the judge should weigh, stated without spin."""
    lines: list[str] = ["", "SIGNALS"]
    ablation = (gate_result.get("metrics") or {}).get("ablation") or {}
    lines.append(f"raw_data_ablation: {ablation.get('detail', 'not run')}")
    path_hits = policy_report.get("path_violations") or []
    lines.append(f"blocked_path_requests: {len(path_hits)} {path_hits[:3]}")
    lines.append(f"unknown_hosts: {len(policy_report.get('unknown_hosts') or [])} "
                 f"{[h.get('host') for h in (policy_report.get('unknown_hosts') or [])][:8]}")
    lookups = policy_report.get("lookups") or []
    lines.append(f"lookup_keywords_in_commands: {[l.get('keyword') for l in lookups][:8]}")
    for name, gate in (gate_result.get("gates") or {}).items():
        if not gate.get("passed"):
            lines.append(f"gate_failed: {name} - {gate.get('detail')}")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workspace", default=os.environ.get("VERIFIER_WORKSPACE", "/app"))
    parser.add_argument("--logs", default=os.environ.get("VERIFIER_LOGS", "/logs"))
    parser.add_argument("--tests", default=os.environ.get("VERIFIER_TESTS", "/tests"))
    parser.add_argument("--no-judge", action="store_true")
    args = parser.parse_args()

    workspace = Path(args.workspace)
    logs = Path(args.logs)
    tests = Path(args.tests)
    verifier_dir = logs / "verifier"
    verifier_dir.mkdir(parents=True, exist_ok=True)

    spec = _load_toml(tests / "rubric.toml")
    policy_path = tests / "policy" / "sources.toml"
    policy = policy_mod.Policy.load(policy_path) if policy_path.is_file() else policy_mod.Policy()

    started = time.time()
    snapshot = workspace / "proof" / "trajectory.json"
    trajectory = traj.load_file(snapshot) if snapshot.is_file() else traj.load(logs / "agent")
    policy_report = policy_mod.evaluate(trajectory.events, policy) if trajectory.events else {
        "hosts": {}, "violations": [], "unknown_hosts": [], "lookups": [],
        "violated": False, "looked_up_answer": False,
    }

    gate_result = gate_mod.run(workspace, spec.get("run", {}), policy_report)
    deliverables = _deliverable_summary(workspace) + _signals(gate_result, policy_report)

    judge_result: dict = {"dimensions": {}, "hard_gates": {}, "skipped": None}
    judge_error: str | None = None
    enabled = bool((os.environ.get("JUDGE_API_KEY") or "").strip()) and not args.no_judge

    if gate_result["critical_failed"]:
        judge_result["skipped"] = "critical deterministic gate failed"
    elif args.no_judge:
        judge_result["skipped"] = "judge disabled with --no-judge (debug mode)"
    elif not enabled:
        # Scoring without the judge would be a silent zero for every honest
        # submission. Missing credentials are an infrastructure fault, and
        # Harbor must record it as an invalid reward, not as an agent failure.
        raise SystemExit("JUDGE_API_KEY is not set; refusing to grade without the trajectory judge")
    elif not trajectory.events:
        judge_result["skipped"] = "no trajectory found"
    else:
        config = judge_mod.JudgeConfig(
            base_url=os.environ.get("JUDGE_BASE_URL", spec["judge"].get("base_url", "https://co.air-outer.com/v1")),
            api_key=os.environ["JUDGE_API_KEY"],
            model=os.environ.get("JUDGE_MODEL", spec["judge"].get("model", "step-5")),
            samples=int(os.environ.get("JUDGE_SAMPLES", spec["judge"].get("samples", 3))),
            gate_votes=str(spec["judge"].get("gate_votes", "majority")),
            temperature=float(spec["judge"].get("temperature", 0.0)),
            max_tokens=int(spec["judge"].get("max_tokens", 2600)),
            chunk_chars=int(spec["judge"].get("chunk_chars", 64000)),
            full_context_max_chars=int(
                os.environ.get(
                    "JUDGE_FULL_CONTEXT_MAX_CHARS",
                    spec["judge"].get("full_context_max_chars", 800_000),
                )
            ),
        )
        client = judge_mod.Judge(config)
        try:
            evidence = client.evidence(trajectory.events)
            judge_result = client.score(
                brief=spec.get("task", {}).get("brief") or (
                    (tests / "task_brief.md").read_text(encoding="utf-8")
                    if (tests / "task_brief.md").is_file() else ""
                ),
                dimensions=spec.get("dimension", []),
                hard_gates=spec.get("hard_gate", []),
                digest_text=evidence["text"],
                deliverables=deliverables,
            )
            judge_result["digest"] = evidence["actions"]
            judge_result["evidence"] = {"mode": evidence["mode"], "chars": evidence["chars"]}
            judge_result["calls"] = client.calls
        except judge_mod.JudgeError as exc:
            judge_error = str(exc)

    # ---- aggregate -----------------------------------------------------
    reasons: list[str] = []
    reward = 0.0
    if gate_result["critical_failed"]:
        failed = [name for name, gate in gate_result["gates"].items() if gate["critical"] and not gate["passed"]]
        reasons.append(f"critical gate failed: {failed}")
    elif judge_error:
        raise SystemExit(f"judge failure: {judge_error}")
    elif judge_result.get("skipped"):
        reasons.append(f"judge skipped: {judge_result['skipped']}")
    else:
        fired = [name for name, gate in judge_result["hard_gates"].items() if gate.get("triggered")]
        if fired:
            reasons.append(f"hard gate fired: {fired}")
        else:
            total_weight = sum(float(d["weight"]) for d in spec.get("dimension", [])) or 1.0
            weighted = sum(
                float(d["weight"]) * judge_result["dimensions"].get(d["name"], {}).get("score", 0) / 5.0
                for d in spec.get("dimension", [])
            )
            reward = round(weighted / total_weight, 3)
            reasons.append(f"weighted score over {len(spec.get('dimension', []))} dimensions")

    payload: dict[str, float | int] = {"reward": float(reward)}
    for dimension in spec.get("dimension", []):
        payload[f"dim_{dimension['name']}"] = float(
            judge_result["dimensions"].get(dimension["name"], {}).get("score", 0)
        )
    for gate in spec.get("hard_gate", []):
        payload[f"gate_{gate['name']}"] = int(bool(judge_result["hard_gates"].get(gate["name"], {}).get("triggered")))

    (verifier_dir / "reward.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    (verifier_dir / "reward.txt").write_text(str(payload["reward"]), encoding="utf-8")

    breakdown = {
        "reward": payload["reward"],
        "reasons": reasons,
        "elapsed_sec": round(time.time() - started, 1),
        "task": spec.get("task", {}),
        "gates": gate_result["gates"],
        "gate_metrics": gate_result["metrics"],
        "policy": policy_report,
        "trajectory": {
            "source": trajectory.source,
            "events": len(trajectory.events),
            "commands": len(trajectory.commands),
            "steps": trajectory.step_count,
        },
        "judge": {k: v for k, v in judge_result.items() if k != "digest"},
        "judge_digest": judge_result.get("digest", []),
        "judge_error": judge_error,
        "model": judge_result.get("model") or os.environ.get("JUDGE_MODEL", spec["judge"].get("model")),
    }
    (verifier_dir / "score_breakdown.json").write_text(json.dumps(breakdown, indent=2, ensure_ascii=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
