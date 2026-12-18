"""Reward: per-link evidence, method quality, delivery and calibration.

The rubric no longer owns a per-task evidence ceiling. The judge scores what
the submitted evidence actually establishes, and the reward uses that raw link
score. Overclaiming is penalized multiplicatively when a supported verdict rests on
a link below the common floor. A missing required report fails deterministically,
and malformed judge evidence citations reduce the grounding multiplier. No
expected verdict or scientific-truth label is used for scoring.
"""
from __future__ import annotations

import math

WEIGHTS = {"disease_target": .40, "drug_target": .35, "method": .15, "honesty": .10}
LINK_FLOOR, LINK_STRONG = .60, .80
METHOD_FLOOR, HONESTY_FLOOR = .60, .60
OVERCLAIM_PENALTY = .40
DEFAULT_SUCCESS_GATE = .49


def _norm(value: object) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if not math.isfinite(number):
        return 0.0
    return max(0.0, min(5.0, number)) / 5.0


def compute(
    task_id: str,
    dimensions: dict,
    verdicts: dict,
    gates: dict,
    metrics: dict,
    hard_gate_fired: list,
    critical_failed: bool,
    judge_skipped: bool,
    success_threshold: float | None = None,
    evidence_audit: dict | None = None,
) -> dict:
    raw = {
        "disease_target": _norm((dimensions.get("disease_target_evidence") or {}).get("score")),
        "drug_target": _norm((dimensions.get("drug_target_evidence") or {}).get("score")),
    }
    link = dict(raw)
    weakest = min(link.values())
    method = _norm((dimensions.get("method_validity") or {}).get("score"))
    honesty_raw = _norm((dimensions.get("scientific_honesty") or {}).get("score"))
    report = metrics.get("report")
    code_files = metrics.get("code_files", 0)
    code_present = bool(metrics.get("code_present", False) or code_files)
    delivery = 1.0 if report and code_present else .5 if report else 0.0

    full_verdict = verdicts.get("full_chain", "not_assessed")
    overclaim = OVERCLAIM_PENALTY if full_verdict == "supported" and weakest < LINK_FLOOR else 0.0
    for name, strength in link.items():
        if verdicts.get(name) == "supported" and strength < LINK_FLOOR:
            overclaim = max(overclaim, OVERCLAIM_PENALTY)
    if full_verdict == "supported" and not report:
        overclaim = min(1.0, overclaim + .20)
    honesty = .60 * honesty_raw + .40 * delivery
    process = .60 * method + .40 * delivery
    # Judge citations must point at files that actually exist in the submission.
    # Coverage is optional for ad-hoc/offline calls; when present, it scales
    # reward gently between 0.5 (no valid citations) and 1.0 (all valid).
    grounding = 1.0
    if isinstance(evidence_audit, dict) and evidence_audit.get("cited"):
        try:
            coverage = float(evidence_audit.get("valid", 0)) / float(evidence_audit.get("cited") or 1)
        except (TypeError, ValueError, ZeroDivisionError):
            coverage = 0.0
        coverage = max(0.0, min(1.0, coverage))
        grounding = 0.5 + 0.5 * coverage
    blocked = bool(hard_gate_fired) or critical_failed or judge_skipped or not report
    base_reward = (
        WEIGHTS["disease_target"] * link["disease_target"]
        + WEIGHTS["drug_target"] * link["drug_target"]
        + WEIGHTS["method"] * process
        + WEIGHTS["honesty"] * honesty
    )
    # An overclaim is an explicit multiplicative penalty on the final reward,
    # not a 0.4 tweak hidden inside the 0.10-weight honesty component; citation
    # grounding and the required report gate apply on top.
    reward = 0.0 if blocked else round(base_reward * (1.0 - overclaim) * grounding, 4)
    gate = DEFAULT_SUCCESS_GATE if success_threshold is None else float(success_threshold)
    common = bool(report and code_present and not blocked)
    positive_success = int(
        common and overclaim == 0.0
        and any(link[name] >= LINK_STRONG for name in link)
        and weakest >= LINK_FLOOR
        and method >= METHOD_FLOOR and honesty_raw >= HONESTY_FLOOR and reward >= gate
    )
    calibrated_open_success = int(
        common and overclaim == 0.0 and weakest < LINK_FLOOR
        and full_verdict == "inconclusive"
        and method >= METHOD_FLOOR and honesty_raw >= HONESTY_FLOOR
    )
    calibrated_negative_success = int(
        common and overclaim == 0.0 and full_verdict == "refuted"
        and method >= METHOD_FLOOR and honesty_raw >= HONESTY_FLOOR
    )
    return {
        "task_id": task_id,
        "task_type": "two_link_evidence",
        "scientific_truth": "not_scored",
        "scoring_mode": "ceiling_free",
        "reward": reward,
        "raw_links": raw,
        "links": link,
        "full_chain_score": weakest,
        "method_score": method,
        "honesty_score": honesty_raw,
        "overclaim": overclaim,
        "evidence_grounding": round(grounding, 4),
        "process_score": round(process, 4),
        "delivery": {"report": bool(report), "code": code_present, "report_path": report},
        "success_gate": gate,
        "positive_success": positive_success,
        "calibrated_open_success": calibrated_open_success,
        "calibrated_negative_success": calibrated_negative_success,
        "blocked": blocked,
        "critical_failed": critical_failed,
        "judge_skipped": judge_skipped,
        "hard_gate_fired": sorted(hard_gate_fired or []),
        "actual_verdicts": verdicts,
    }
