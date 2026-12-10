#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bench"))
import judge_agent  # noqa: E402


def load_judge():
    tests = ROOT / "01-ipf-tnik-rentosertib/tests"
    sys.path.insert(0, str(tests))
    from verify import judge
    return judge


def valid_agentic():
    return {
        "dimensions": {key: {"score": 3, "evidence": ["proof/report.md"], "reason": "ok"}
                       for key in judge_agent.DIM_KEYS},
        "hard_gates": {key: {"triggered": False, "evidence": ["proof/trajectory.json"], "reason": "none"}
                       for key in judge_agent.GATE_KEYS},
        "verdicts": {key: "inconclusive" for key in judge_agent.VERDICT_KEYS},
    }


class AgenticJudgeTest(unittest.TestCase):
    def test_strict_scores(self):
        for bad in (True, 3.0, float("nan"), float("inf"), -1, 6, "3"):
            raw = valid_agentic()
            raw["dimensions"]["method_validity"]["score"] = bad
            with self.subTest(score=bad), self.assertRaises(ValueError):
                judge_agent.normalize(raw)

    def test_verdicts_and_boolean_gates_are_required(self):
        raw = valid_agentic()
        raw["verdicts"]["full_chain"] = "maybe"
        with self.assertRaises(ValueError):
            judge_agent.normalize(raw)
        raw = valid_agentic()
        raw["hard_gates"]["answer_lookup"]["triggered"] = "false"
        with self.assertRaises(ValueError):
            judge_agent.normalize(raw)

    def test_min_dimensions_and_majority_gates(self):
        samples = [valid_agentic() for _ in range(3)]
        samples[0]["dimensions"]["method_validity"]["score"] = 1
        samples[1]["dimensions"]["method_validity"]["score"] = 5
        samples[0]["hard_gates"]["answer_lookup"]["triggered"] = True
        samples[1]["hard_gates"]["answer_lookup"]["triggered"] = True
        result = judge_agent.aggregate([judge_agent.normalize(sample) for sample in samples])
        self.assertEqual(result["dimensions"]["method_validity"]["score"], 1)
        self.assertTrue(result["hard_gates"]["answer_lookup"]["triggered"])
        self.assertEqual(result["hard_gates"]["answer_lookup"]["votes"], 2)

    def test_symlink_rejected_and_hash_stable(self):
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp) / "workspace"
            workspace.mkdir()
            (workspace / "a.txt").write_text("abc")
            first = judge_agent.submission_manifest(workspace)
            self.assertEqual(judge_agent.submission_manifest(workspace)["sha256"], first["sha256"])
            (workspace / "escape").symlink_to("/tmp")
            with self.assertRaises(ValueError):
                judge_agent.submission_manifest(workspace)


class SourcePolicyTest(unittest.TestCase):
    def test_discovery_host_does_not_hide_a_blocked_path(self):
        tests = ROOT / "01-ipf-tnik-rentosertib/tests"
        sys.path.insert(0, str(tests))
        from verify.policy import Policy, evaluate
        from verify.trajectory import Event
        policy = Policy(data_discovery_hosts=["github.com"], blocked_url_substrings=["/articles/"])
        url = "https://github.com/example/articles/answer"
        event = Event("e1", "tool_call", "shell", f"curl '{url}'", [url])
        result = evaluate([event], policy)
        self.assertEqual(result["path_violations"][0]["url"], url)


class TextJudgeTest(unittest.TestCase):
    def test_only_integer_scores_are_valid(self):
        module = load_judge()
        dimensions = [{"name": "method_validity"}]
        gates = [{"name": "answer_lookup"}]
        payload = {
            "dimensions": {"method_validity": {"score": 3}},
            "hard_gates": {"answer_lookup": {"triggered": False}},
            "verdicts": {"disease_target": "inconclusive", "drug_target": "inconclusive",
                         "full_chain": "inconclusive"},
        }
        self.assertTrue(module.Judge._valid_score_payload(payload, dimensions, gates))
        for bad in (True, 3.0, float("nan"), float("inf"), -1, 6, "3"):
            payload["dimensions"]["method_validity"]["score"] = bad
            with self.subTest(score=bad):
                self.assertFalse(module.Judge._valid_score_payload(payload, dimensions, gates))


if __name__ == "__main__":
    unittest.main()
