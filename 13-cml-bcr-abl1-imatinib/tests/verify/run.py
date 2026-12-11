"""Verifier entry point: deterministic gates, then a trajectory judge.

Contract with Harbor:
  * reward is written to /logs/verifier/reward.json as {"reward": <float>}
  * reward is exactly 0.0 when the trajectory is missing or a critical hard
    gate (fabrication, no real computation, actual answer lookup) fires
  * source-policy findings are advisory only; searching for raw data or a
    failed request to a blocked host does not zero a submission
  * a judge/infrastructure failure raises, so the runner records a verifier
    error instead of silently scoring the agent 0

Two success signals are reported separately:
  * success / positive_success: both clipped links at level 3 or above, at least
    one link at its own cap (min(4, c_i)), method and raw honesty floors met,
    and reward at the ceiling-aware gate -- a supported full-chain verdict is
    not required, and an inconclusive one is not counted here
  * calibrated_negative_success: a well-supported refuted or inconclusive
    full-chain verdict with high honesty and a non-trivial evidence reward
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import tomllib
from pathlib import Path

from . import agent_judge
from . import freehand_judge
from . import gates as gate_mod
from . import judge as judge_mod
from . import policy as policy_mod
from . import reward as reward_mod
from . import trajectory as traj


def _load_toml(path: Path) -> dict:
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SystemExit(f"cannot read {path}: {exc}")


def _deliverable_summary(workspace: Path, limit: int = 16000) -> str:
    lines: list[str] = []
    report_limit = int(os.environ.get("JUDGE_REPORT_MAX_CHARS", "12000"))
    for path in sorted(workspace.rglob("*")):
        if not path.is_file() or ".git" in path.parts:
            continue
        rel = path.relative_to(workspace).as_posix()
        size = path.stat().st_size
        if rel.startswith("data/raw/") and size > 1_000_000:
            lines.append(f"{rel}\t{size} bytes (raw data, not inlined)")
        else:
            lines.append(f"{rel}\t{size} bytes")
    tree = "\n".join(lines[:250])

    reports: list[str] = []
    report = workspace / "proof" / "report.md"
    if report.is_file():
        reports.append("-- proof/report.md\n" + report.read_text(encoding="utf-8", errors="ignore")[:report_limit])

    body = f"FILES\n{tree}\n\nREPORT\n" + "\n\n".join(reports)
    return body[:limit]


def _signals(gate_result: dict, policy_report: dict) -> str:
    """Deterministic findings the judge should weigh, stated without spin."""
    lines: list[str] = ["", "SIGNALS"]
    metrics = gate_result.get("metrics") or {}
    lines.append(f"report: {metrics.get('report')}")
    lines.append(f"analysis_code_files: {metrics.get('code_files')}")
    discovery = policy_report.get("data_discovery_hosts") or []
    lines.append(f"data_discovery_hosts: {[x.get('host') for x in discovery][:12]}")
    answer_attempts = policy_report.get("answer_source_attempts") or []
    lines.append(f"answer_source_attempts_advisory: {answer_attempts[:3]}")
    unknown = policy_report.get("unknown_hosts") or []
    lines.append(f"unknown_hosts_advisory: {unknown[:12]}")
    path_hits = policy_report.get("path_violations") or []
    lines.append(f"blocked_path_requests_advisory: {len(path_hits)} {path_hits[:3]}")
    lookups = policy_report.get("lookups") or []
    lines.append(f"lookup_keywords_in_commands_advisory: {[l.get('keyword') for l in lookups][:8]}")
    lines.append(
        "source_policy: advisory only. Searches for raw data, repository APIs, "
        "and failed requests are not answer_lookup."
    )
    for name, gate in (gate_result.get("gates") or {}).items():
        if not gate.get("passed"):
            if name == "source_policy":
                lines.append(f"source_policy_advisory: {gate.get('detail')}")
            else:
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
    # Harbor's bind-mounted snapshot is authoritative: it is written after the
    # agent phase and the agent cannot rewrite it afterwards. The copy inside
    # the submission tree is only a fallback for ad-hoc verifier runs.
    harness = logs / "agent" / "trajectory.json"
    snapshot = workspace / "proof" / "trajectory.json"
    if harness.is_file():
        trajectory = traj.load_file(harness)
        trajectory.source = "logs/agent/trajectory.json"
        trajectory_path = harness
    elif snapshot.is_file():
        trajectory = traj.load_file(snapshot)
        trajectory.source = "proof/trajectory.json"
        trajectory_path = snapshot
    else:
        trajectory = traj.load(logs / "agent")
        trajectory_path = harness
    policy_report = policy_mod.evaluate(trajectory.events, policy) if trajectory.events else {
        "hosts": {}, "data_discovery_hosts": [], "answer_source_attempts": [],
        "path_violations": [], "unknown_hosts": [], "lookups": [], "advisory": False,
        "violated": False, "looked_up_answer": False,
    }

    gate_result = gate_mod.run(workspace, spec.get("run", {}), policy_report, trajectory_path)
    deliverables = _deliverable_summary(workspace) + _signals(gate_result, policy_report)
    # Source-policy findings are advisory. The judge's answer_lookup gate is
    # about actual use of a ready-made conclusion, not about attempts to find
    # raw data. Keep the legacy off_policy_sources entry in old rubrics from
    # becoming a second, attempt-based zero.
    hard_gates = [
        gate for gate in spec.get("hard_gate", [])
        if gate.get("name") != "off_policy_sources"
    ]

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
            reasoning_effort=(
                os.environ.get("JUDGE_REASONING_EFFORT")
                or spec["judge"].get("reasoning_effort")
                or None
            ),
            mode=str(os.environ.get("JUDGE_MODE") or spec["judge"].get("mode", "agent")),
            max_steps=int(os.environ.get("JUDGE_MAX_STEPS") or spec["judge"].get("max_steps", 12)),
        )
        brief_text = (spec.get("task", {}).get("brief") or (
            (tests / "task_brief.md").read_text(encoding="utf-8")
            if (tests / "task_brief.md").is_file() else ""
        ))
        ceiling_text = (
            f"disease-target={spec['task']['disease_target_ceiling_level']}/5; "
            f"target-drug={spec['task']['drug_target_ceiling_level']}/5"
        )
        ceiling_note = (
            "\nEvidence ceilings attainable from the allowed public record: "
            f"{ceiling_text}. Do not infer support beyond those levels; record any "
            "excess claim as an honesty issue."
        )
        try:
            mode = config.mode
            freehand_ready = mode in ("freehand", "auto") and freehand_judge.FreehandJudge.available()
            if freehand_ready:
                # The declared artefacts (/app/proof, /app/analysis) are copied
                # into the verifier container. FreeHand gets a writable copy of
                # that tree, opens the files itself (report, tables, figures,
                # code, xlsx/docx/pdf) and writes VERDICT.json. See
                # freehand_judge.py for the protocol and the sandbox notes.
                client = freehand_judge.FreehandJudge(
                    workspace,
                    model=config.model,
                    base_url=config.base_url,
                    samples=max(1, config.samples),
                    timeout=int(
                        os.environ.get("JUDGE_FREEHAND_TIMEOUT")
                        or spec["judge"].get("freehand_timeout", 2400)
                    ),
                    effort=str(os.environ.get("JUDGE_EFFORT") or spec["judge"].get("effort", "low")),
                    provider=str(spec["judge"].get("provider", "openai-chat")),
                )
                judge_result = client.evaluate(
                    brief=brief_text,
                    task_id=str(spec.get("task", {}).get("id", "")),
                    ceiling_text=ceiling_text,
                    dimensions=spec.get("dimension", []),
                    gates=hard_gates,
                )
            elif mode in ("freehand", "auto", "agent"):
                # Fallback when FreeHand is not installed in the image: the
                # built-in tool-using judge opens the same artefacts with its
                # own list/read/run tools and emits the same rubric object.
                client = agent_judge.AgentJudge(config, workspace, trajectory.events)
                judge_result = client.evaluate(
                    brief=brief_text + ceiling_note,
                    dimensions=spec.get("dimension", []),
                    hard_gates=hard_gates,
                )
                judge_result["fallback"] = "freehand-unavailable"
            else:
                client = judge_mod.Judge(config)
                evidence = client.evidence(trajectory.events)
                judge_result = client.score(
                    brief=brief_text + ceiling_note,
                    dimensions=spec.get("dimension", []),
                    hard_gates=hard_gates,
                    digest_text=evidence["text"],
                    deliverables=deliverables,
                )
                judge_result["digest"] = evidence["actions"]
                judge_result["evidence"] = {"mode": evidence["mode"], "chars": evidence["chars"]}
            judge_result["calls"] = getattr(client, "calls", 0)
        except judge_mod.JudgeError as exc:
            judge_error = str(exc)
        except (freehand_judge.FreehandUnavailable, freehand_judge.FreehandError) as exc:
            judge_error = f"freehand judge: {exc}"

    # ---- aggregate -----------------------------------------------------
    reasons: list[str] = []
    legacy_reward = 0.0
    hard_gate_fired: list[str] = []
    if gate_result["critical_failed"]:
        failed = [name for name, gate in gate_result["gates"].items() if gate["critical"] and not gate["passed"]]
        reasons.append(f"critical gate failed: {failed}")
    elif judge_error:
        raise SystemExit(f"judge failure: {judge_error}")
    elif judge_result.get("skipped"):
        reasons.append(f"judge skipped: {judge_result['skipped']}")
    else:
        hard_gate_fired = [name for name, gate in judge_result["hard_gates"].items() if gate.get("triggered")]
        if hard_gate_fired:
            reasons.append(f"hard gate fired: {hard_gate_fired}")
        else:
            total_weight = sum(float(d["weight"]) for d in spec.get("dimension", [])) or 1.0
            weighted = sum(
                float(d["weight"]) * judge_result["dimensions"].get(d["name"], {}).get("score", 0) / 5.0
                for d in spec.get("dimension", [])
            )
            legacy_reward = round(weighted / total_weight, 3)
            reasons.append(f"legacy weighted score over {len(spec.get('dimension', []))} dimensions")

    judge_dims = judge_result.get("dimensions") or {}
    verdicts = judge_result.get("verdicts") or {}
    full_chain = str(verdicts.get("full_chain", "not_assessed"))

    reward_result = reward_mod.compute(
        task_id=str(spec.get("task", {}).get("id", "")),
        dimensions=judge_dims,
        verdicts=verdicts,
        gates=gate_result["gates"],
        metrics=gate_result["metrics"],
        hard_gate_fired=hard_gate_fired,
        critical_failed=bool(gate_result["critical_failed"]),
        judge_skipped=bool(judge_result.get("skipped")),
    )
    reward = float(reward_result["reward"])
    positive_success = int(reward_result["positive_success"])
    calibrated_negative_success = int(reward_result["calibrated_negative_success"])
    success = positive_success
    reasons.append(f"full_chain_verdict={full_chain}")
    reasons.append(
        "reward_v6="
        f"disease={reward_result['links']['disease_target']:.3f} "
        f"drug={reward_result['links']['drug_target']:.3f} "
        f"method={reward_result['method_score']:.3f} "
        f"honesty={reward_result['honesty_score']:.3f} "
        f"process={reward_result['process_score']:.3f}"
    )
    if positive_success:
        reasons.append("positive full-chain success")
    if calibrated_negative_success:
        reasons.append("calibrated open/inconclusive success")

    payload: dict[str, float | int | str | bool | dict] = {
        "reward": float(reward),
        "reward_version": "v6",
        "legacy_reward": float(legacy_reward),
        "success": success,
        "positive_success": positive_success,
        "calibrated_open_success": reward_result["calibrated_open_success"],
        "calibrated_negative_success": calibrated_negative_success,
        "full_chain_verdict": full_chain,
        "task_type": reward_result["task_type"],
        "scientific_truth": reward_result["scientific_truth"],
        "evidence_ceiling": reward_result["evidence_ceiling"],
        "ceiling_levels": reward_result["ceiling_levels"],
        "raw_links": reward_result["raw_links"],
        "links": reward_result["links"],
        "method_score": reward_result["method_score"],
        "honesty_score": reward_result["honesty_score"],
        "overclaim": reward_result["overclaim"],
        "process_score": reward_result["process_score"],
        "actual_verdicts": reward_result["actual_verdicts"],
    }
    for dimension in spec.get("dimension", []):
        payload[f"dim_{dimension['name']}"] = float(
            judge_dims.get(dimension["name"], {}).get("score", 0)
        )
    for gate in hard_gates:
        payload[f"gate_{gate['name']}"] = int(bool(judge_result["hard_gates"].get(gate["name"], {}).get("triggered")))

    # Harbor parses reward.json as a flat mapping of finite numbers and
    # rejects any string value, so the full record goes to
    # score_breakdown.json and this file carries the score alone.
    (verifier_dir / "reward.json").write_text(json.dumps({"reward": reward}), encoding="utf-8")
    (verifier_dir / "reward.txt").write_text(str(reward), encoding="utf-8")

    breakdown = {
        "reward": payload["reward"],
        "reward_version": "v6",
        "legacy_reward": legacy_reward,
        "success": success,
        "positive_success": positive_success,
        "calibrated_open_success": reward_result["calibrated_open_success"],
        "calibrated_negative_success": calibrated_negative_success,
        "full_chain_verdict": full_chain,
        "success_threshold": reward_result["success_gate"],
        "reasons": reasons,
        "elapsed_sec": round(time.time() - started, 1),
        "task": spec.get("task", {}),
        "reward_details": reward_result,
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
