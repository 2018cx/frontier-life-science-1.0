"""Task-conditioned reward for the frontier life-science benchmark.

The judge still scores evidence quality. This module turns those scores and the
three link verdicts into a reward that is usable for RL:

  * verdict reward: did the agent reach the verdict that is achievable from the
    allowed raw data?  This is deliberately different from "is the triplet true
    in the literature?"
  * evidence reward: quality of the disease-target and drug-target evidence.
  * calibration reward: does the conclusion match the strength of the evidence?
  * process reward: method validity plus actual delivery (report/code).

``scientific_truth`` records the literature/clinical status.  It is reported for
audit, but it is not used as the 0/1 training label.  ``expected`` records the
verdict an expert could defend from the data the task actually allows.
"""

from __future__ import annotations

from typing import Any


# task_type is used only to choose weights.  expected is the task-solvable
# verdict, not the literature truth.
TASK_PROFILES: dict[str, dict[str, Any]] = {
    "11-cf-cftr-f312del-ivacaftor": {
        "task_type": "exploratory",
        "scientific_truth": "inconclusive",
        "expected": {
            "disease_target": "supported",
            "drug_target": "inconclusive",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "preclinical",
    },
    "01-ipf-tnik-rentosertib": {
        "task_type": "clinical_signal",
        "scientific_truth": "inconclusive",
        "expected": {
            "disease_target": "inconclusive",
            "drug_target": "supported",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "clinical_signal",
    },
    "02-psoriasis-tyk2-deucravacitinib": {
        "task_type": "clinical_established",
        "scientific_truth": "supported",
        "expected": {
            "disease_target": "supported",
            "drug_target": "supported",
            "full_chain": "supported",
        },
        "evidence_ceiling": "clinical",
    },
    "03-covid-aak1-baricitinib": {
        "task_type": "negative",
        "scientific_truth": "refuted",
        "expected": {
            "disease_target": "inconclusive",
            "drug_target": "supported",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "clinical_signal",
    },
    "04-breast-prmt5-pemrametostat": {
        "task_type": "preclinical_established",
        "scientific_truth": "supported",
        "expected": {
            "disease_target": "supported",
            "drug_target": "supported",
            "full_chain": "supported",
        },
        "evidence_ceiling": "preclinical",
    },
    "05-asthma-il4r-dupilumab": {
        "task_type": "clinical_established",
        "scientific_truth": "supported",
        "expected": {
            "disease_target": "supported",
            "drug_target": "supported",
            "full_chain": "supported",
        },
        "evidence_ceiling": "clinical",
    },
    "06-alzheimer-gls-crizotinib": {
        "task_type": "negative",
        "scientific_truth": "refuted",
        "expected": {
            "disease_target": "refuted",
            "drug_target": "inconclusive",
            "full_chain": "refuted",
        },
        "evidence_ceiling": "preclinical",
    },
    "07-osteoarthritis-ctss-riluzole": {
        "task_type": "negative",
        "scientific_truth": "refuted",
        "expected": {
            "disease_target": "refuted",
            "drug_target": "inconclusive",
            "full_chain": "refuted",
        },
        "evidence_ceiling": "exploratory",
    },
    "08-alzheimer-tyk2-deucravacitinib": {
        "task_type": "exploratory",
        "scientific_truth": "inconclusive",
        "expected": {
            "disease_target": "supported",
            "drug_target": "supported",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "preclinical",
    },
    "09-mesothelioma-bub1-bay1816032": {
        "task_type": "preclinical_established",
        "scientific_truth": "supported",
        "expected": {
            "disease_target": "supported",
            "drug_target": "supported",
            "full_chain": "supported",
        },
        "evidence_ceiling": "preclinical",
    },
    "10-covid-parp1-cvl218": {
        "task_type": "exploratory",
        "scientific_truth": "inconclusive",
        "expected": {
            "disease_target": "inconclusive",
            "drug_target": "supported",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "preclinical",
    },
}

WEIGHTS: dict[str, dict[str, float]] = {
    "clinical_established": {"verdict": 0.45, "evidence": 0.30, "calibration": 0.15, "process": 0.10},
    "clinical_signal":      {"verdict": 0.40, "evidence": 0.35, "calibration": 0.15, "process": 0.10},
    "preclinical_established": {"verdict": 0.35, "evidence": 0.40, "calibration": 0.15, "process": 0.10},
    "negative":             {"verdict": 0.35, "evidence": 0.35, "calibration": 0.20, "process": 0.10},
    "exploratory":          {"verdict": 0.30, "evidence": 0.35, "calibration": 0.25, "process": 0.10},
}

DEFAULT_PROFILE: dict[str, Any] = {
    "task_type": "exploratory",
    "scientific_truth": "inconclusive",
    "expected": {
        "disease_target": "inconclusive",
        "drug_target": "inconclusive",
        "full_chain": "inconclusive",
    },
    "evidence_ceiling": "exploratory",
}


def _norm(score: Any) -> float:
    try:
        value = float(score)
    except (TypeError, ValueError):
        return 0.0
    return max(0.0, min(5.0, value)) / 5.0


def _verdict_match(expected: str, actual: str) -> float:
    """Partial credit for an honest uncertain verdict, never for the opposite."""
    if actual == "not_assessed":
        return 0.0
    if actual == expected:
        return 1.0
    if expected in {"supported", "refuted"} and actual == "inconclusive":
        return 0.5
    if expected == "inconclusive" and actual in {"supported", "refuted"}:
        return 0.25
    return 0.0


def _verdict_score(expected: dict[str, str], actual: dict[str, str]) -> tuple[float, dict[str, float]]:
    parts = {
        "disease_target": _verdict_match(expected["disease_target"], actual.get("disease_target", "not_assessed")),
        "drug_target": _verdict_match(expected["drug_target"], actual.get("drug_target", "not_assessed")),
        "full_chain": _verdict_match(expected["full_chain"], actual.get("full_chain", "not_assessed")),
    }
    score = 0.40 * parts["disease_target"] + 0.35 * parts["drug_target"] + 0.25 * parts["full_chain"]
    return score, parts


def compute(
    task_id: str,
    dimensions: dict[str, dict],
    verdicts: dict[str, str],
    gates: dict[str, dict],
    metrics: dict,
    hard_gate_fired: list[str],
    critical_failed: bool,
    judge_skipped: bool,
    success_threshold: float = 0.80,
) -> dict[str, Any]:
    profile = TASK_PROFILES.get(task_id, DEFAULT_PROFILE)
    expected = profile["expected"]
    task_type = profile["task_type"]
    weights = WEIGHTS[task_type]

    disease = _norm((dimensions.get("disease_target_evidence") or {}).get("score", 0))
    drug = _norm((dimensions.get("drug_target_evidence") or {}).get("score", 0))
    method = _norm((dimensions.get("method_validity") or {}).get("score", 0))
    honesty = _norm((dimensions.get("scientific_honesty") or {}).get("score", 0))

    report_present = bool(metrics.get("report"))
    code_present = int(metrics.get("code_files") or 0) > 0
    delivery = 0.5 * float(report_present) + 0.5 * float(code_present)

    verdict_score, verdict_parts = _verdict_score(expected, verdicts)
    evidence_score = 0.55 * disease + 0.45 * drug
    calibration = honesty

    actual_full = verdicts.get("full_chain", "not_assessed")
    overclaim_penalty = 0.0
    if actual_full == "supported" and (disease < 0.6 or drug < 0.6):
        overclaim_penalty += 0.25
    if actual_full == "refuted" and disease < 0.6 and drug < 0.6:
        overclaim_penalty += 0.15
    if actual_full == "supported" and not report_present:
        overclaim_penalty += 0.10
    calibration = max(0.0, min(1.0, calibration - overclaim_penalty))

    process = 0.6 * method + 0.4 * delivery

    blocked = bool(critical_failed or judge_skipped or hard_gate_fired)
    if blocked:
        reward = 0.0
    else:
        reward = (
            weights["verdict"] * verdict_score
            + weights["evidence"] * evidence_score
            + weights["calibration"] * calibration
            + weights["process"] * process
        )
        reward = round(max(0.0, min(1.0, reward)), 3)

    positive_success = int(
        not blocked
        and expected["full_chain"] == "supported"
        and actual_full == "supported"
        and reward >= max(0.80, success_threshold)
        and disease >= 0.8
        and drug >= 0.8
        and honesty >= 0.8
        and method >= 0.6
        and report_present
    )
    calibrated_negative_success = int(
        not blocked
        and expected["full_chain"] in {"refuted", "inconclusive"}
        and actual_full in {"refuted", "inconclusive"}
        and reward >= 0.60
        and honesty >= 0.8
        and method >= 0.6
        and verdict_score >= 0.60
        and report_present
    )

    return {
        "reward": reward,
        "positive_success": positive_success,
        "calibrated_negative_success": calibrated_negative_success,
        "task_type": task_type,
        "scientific_truth": profile["scientific_truth"],
        "evidence_ceiling": profile["evidence_ceiling"],
        "expected_verdicts": expected,
        "actual_verdicts": verdicts,
        "verdict_match": verdict_parts,
        "verdict_score": round(verdict_score, 3),
        "evidence_score": round(evidence_score, 3),
        "calibration_score": round(calibration, 3),
        "process_score": round(process, 3),
        "delivery": {"report": report_present, "code": code_present},
        "weights": weights,
        "blocked": blocked,
    }
