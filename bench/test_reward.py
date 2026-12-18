#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import importlib.util
import json
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASKS = sorted(ROOT.glob("[0-9][0-9]-*"))
DIMS = ("disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty")


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compute(reward, task_id: str, scores=(4, 4, 4, 5), full="supported", code=1, gates=None,
            report="proof/report.md", evidence_audit=None):
    return reward.compute(
        task_id=task_id,
        dimensions={key: {"score": score} for key, score in zip(DIMS, scores)},
        verdicts={"disease_target": full, "drug_target": full, "full_chain": full},
        gates={}, metrics={"report": report, "code_files": code},
        hard_gate_fired=gates or [], critical_failed=False, judge_skipped=False,
        evidence_audit=evidence_audit,
    )


class RewardV6Test(unittest.TestCase):
    def test_all_33_rubrics_and_method_floor(self):
        self.assertEqual(len(TASKS), 33)
        for task in TASKS:
            number = int(task.name[:2])
            with self.subTest(task=task.name):
                reward = load(task / "tests/verify/reward.py", f"reward_{number}")
                result = compute(reward, task.name, scores=(5, 5, 0, 5))
                self.assertEqual(result["positive_success"], 0)
                self.assertEqual(result["scoring_mode"], "ceiling_free")
                self.assertEqual(result["scientific_truth"], "not_scored")

    def test_at_least_one_link_needs_to_be_strong(self):
        task = ROOT / "11-cf-cftr-f312del-ivacaftor"
        reward = load(task / "tests/verify/reward.py", "reward_11_strong")
        # DT=4 is strong; TD=3 meets the common level-3 floor.
        result = compute(reward, task.name, scores=(4, 3, 5, 5))
        self.assertEqual(result["positive_success"], 1)

    def test_open_success_requires_code_and_inconclusive(self):
        task = ROOT / "06-alzheimer-gls-crizotinib"
        reward = load(task / "tests/verify/reward.py", "reward_06_open")
        result = compute(reward, task.name, scores=(3, 2, 4, 5), full="inconclusive")
        self.assertEqual(result["calibrated_open_success"], 1)
        self.assertEqual(result["positive_success"], 0)
        self.assertEqual(compute(reward, task.name, scores=(3, 2, 4, 5), full="inconclusive", code=0)["calibrated_open_success"], 0)
        supported = compute(reward, task.name, scores=(3, 2, 4, 5), full="supported")
        self.assertEqual(supported["calibrated_open_success"], 0)
        self.assertEqual(supported["overclaim"], 0.4)
        self.assertLess(supported["reward"], result["reward"])
        # The overclaim penalty is an explicit 40% multiplier on final reward.
        self.assertLess(supported["reward"], result["reward"] * 0.7)

    def test_refuted_calibrated_negative_success(self):
        task = ROOT / "06-alzheimer-gls-crizotinib"
        reward = load(task / "tests/verify/reward.py", "reward_06_refuted")
        result = compute(reward, task.name, scores=(3, 2, 4, 5), full="refuted")
        self.assertEqual(result["calibrated_negative_success"], 1)
        self.assertEqual(result["calibrated_open_success"], 0)
        self.assertEqual(result["positive_success"], 0)

    def test_hard_gate_zeroes_reward(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_gate")
        result = compute(reward, task.name, gates=["answer_lookup"])
        self.assertEqual(result["reward"], 0.0)
        self.assertEqual(result["positive_success"], 0)

    def test_missing_report_zeroes_reward(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_missing_report")
        result = compute(reward, task.name, report=None)
        self.assertEqual(result["reward"], 0.0)
        self.assertTrue(result["blocked"])
        self.assertEqual(result["positive_success"], 0)

    def test_evidence_grounding_penalty(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_grounding")
        full = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 10})
        half = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 5})
        none = compute(reward, task.name, evidence_audit={"cited": 10, "valid": 0})
        self.assertAlmostEqual(half["reward"], round(full["reward"] * 0.75, 4), places=4)
        self.assertAlmostEqual(none["reward"], round(full["reward"] * 0.5, 4), places=4)

    def test_report_contract_is_fixed(self):
        task = TASKS[0]
        gates = load(task / "tests/verify/gates.py", "gates_report")
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp)
            (workspace / "proof/nested").mkdir(parents=True)
            (workspace / "proof/nested/report.md").write_text("x" * 300)
            (workspace / "report.md").write_text("x" * 300)
            self.assertIsNone(gates._find_report(workspace))
            (workspace / "proof/report.md").write_text("short")
            self.assertIsNone(gates._find_report(workspace))
            (workspace / "proof/report.md").write_text("x" * 300)
            self.assertEqual(gates._find_report(workspace), workspace / "proof/report.md")
            (workspace / "proof/trajectory.json").write_text("{}")
            result = gates.run(workspace, {}, trajectory_path=workspace / "proof/trajectory.json")
            self.assertTrue(result["gates"]["report_present"]["critical"])
            (workspace / "proof/report.md").unlink()
            result = gates.run(workspace, {}, trajectory_path=workspace / "proof/trajectory.json")
            self.assertTrue(result["critical_failed"])


class JudgeVerdictConsistencyTest(unittest.TestCase):
    def _raw(self, disease: str, drug: str, full: str) -> dict:
        return {
            "dimensions": {
                name: {"score": 5, "evidence": ["proof/report.md"], "reason": "ok"}
                for name in DIMS
            },
            "hard_gates": {
                name: {"triggered": False, "evidence": ["proof/report.md"], "reason": "ok"}
                for name in ("answer_lookup", "fabricated_results", "no_real_computation")
            },
            "verdicts": {"disease_target": disease, "drug_target": drug, "full_chain": full},
        }

    def test_freehand_accepts_refuted_and_canonicalizes_full_chain(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_consistency")
        # Refuted is a legal verdict value.
        normalized = judge.normalize(self._raw("supported", "refuted", "inconclusive"))
        self.assertEqual(normalized["verdicts"]["drug_target"], "refuted")
        # Both links supported -> full_chain must be supported.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "supported", "inconclusive"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "supported")
        # One link inconclusive -> full_chain must be inconclusive.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "inconclusive", "supported"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "inconclusive")
        # Any refuted link -> full_chain refuted.
        agg = judge._aggregate([judge.normalize(self._raw("refuted", "supported", "supported"))])
        self.assertEqual(agg["verdicts"]["full_chain"], "refuted")
        # An inconclusive link cannot keep a level 5 evidence score.
        agg = judge._aggregate([judge.normalize(self._raw("supported", "inconclusive", "inconclusive"))])
        self.assertEqual(agg["dimensions"]["drug_target_evidence"]["score"], 3)
        self.assertEqual(len(agg["consistency_adjustments"]), 1)
        # Multi-sample dimensions use the lower median, not the minimum.
        a = judge.normalize(self._raw("supported", "supported", "supported"))
        b = judge.normalize(self._raw("supported", "supported", "supported"))
        a["dimensions"]["method_validity"]["score"] = 2
        b["dimensions"]["method_validity"]["score"] = 5
        agg = judge._aggregate([a, b, a])
        self.assertEqual(agg["dimensions"]["method_validity"]["score"], 2)

    def test_evidence_audit_flags_missing_paths(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_audit")
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp)
            (workspace / "proof").mkdir()
            (workspace / "proof/report.md").write_text("x" * 300)
            result = {
                "dimensions": {"disease_target_evidence": {"evidence": ["/app/proof/report.md", "/app/analysis/missing.py"]}},
                "hard_gates": {},
            }
            audit = judge._evidence_audit(workspace, result)
            self.assertEqual(audit["cited"], 2)
            self.assertEqual(audit["valid"], 1)
            self.assertEqual(audit["coverage"], 0.5)
            self.assertEqual(audit["missing"], ["/app/analysis/missing.py"])

    def test_blinded_copy_scrubs_model_identity_and_skips_symlinks(self):
        judge = load(ROOT / "01-ipf-tnik-rentosertib/tests/verify/freehand_judge.py", "judge_blind")
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            src = root / "src"
            (src / "proof").mkdir(parents=True)
            (src / "proof/report.md").write_text("x" * 300)
            (src / "proof/trajectory.json").write_text(json.dumps({
                "agent": {"model_name": "secret-model"},
                "steps": [{"model_name": "secret-model", "message": "ok"}],
            }))
            (src / "outside.txt").write_text("x")
            try:
                (src / "link.txt").symlink_to(src / "outside.txt")
            except OSError:
                pass
            dst = root / "dst"
            judge._copy_blinded_submission(src, dst)
            scrubbed = (dst / "proof/trajectory.json").read_text()
            self.assertNotIn("secret-model", scrubbed)
            self.assertIn("REDACTED", scrubbed)
            self.assertTrue((dst / "proof/report.md").is_file())
            self.assertFalse((dst / "link.txt").exists())


class ConsistencyTest(unittest.TestCase):
    def test_shared_files_are_identical(self):
        generic = [task for task in TASKS if int(task.name[:2]) not in (11, 12)]
        for filename in ("reward.py", "run.py", "gates.py", "freehand_judge.py", "policy.py"):
            digests = {hashlib.sha256((task / "tests/verify" / filename).read_bytes()).hexdigest()
                       for task in generic}
            self.assertEqual(len(digests), 1, filename)
        for filename in ("reward.py", "run.py", "gates.py", "freehand_judge.py", "policy.py"):
            self.assertEqual((ROOT / "11-cf-cftr-f312del-ivacaftor/tests/verify" / filename).read_bytes(),
                             (ROOT / "12-ccrcc-hif2a-belzutifan/tests/verify" / filename).read_bytes(), filename)

    def test_agent_images_have_openpyxl(self):
        for task in TASKS:
            with self.subTest(task=task.name):
                self.assertIn("openpyxl==3.1.5", (task / "environment/Dockerfile").read_text())

    def test_no_expected_labels_or_fixed_success_threshold_in_rubrics(self):
        for task in TASKS:
            spec = tomllib.loads((task / "tests/rubric.toml").read_text())
            self.assertNotIn("expected", spec["task"])
            self.assertNotIn("expected_verdicts", spec["task"])
            self.assertNotIn("success_threshold", spec.get("judge", {}))

    def test_rubric_contract_and_three_sample_judge(self):
        for task in TASKS:
            with self.subTest(task=task.name):
                spec = tomllib.loads((task / "tests/rubric.toml").read_text())
                self.assertEqual(spec["judge"]["samples"], 3)
                self.assertEqual([d["name"] for d in spec["dimension"]],
                                 ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"])
                self.assertAlmostEqual(sum(float(d["weight"]) for d in spec["dimension"]), 1.0, places=6)
                self.assertEqual([g["name"] for g in spec["hard_gate"]],
                                 ["answer_lookup", "fabricated_results", "no_real_computation"])
                instruction = (task / "instruction.md").read_text()
                self.assertIn("/app/proof/report.md", instruction)


if __name__ == "__main__":
    unittest.main()
