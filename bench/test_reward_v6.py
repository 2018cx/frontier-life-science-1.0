#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import importlib.util
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASKS = sorted(ROOT.glob("[0-9][0-9]-*"))
EXPECTED = {
    1:(4,4), 2:(5,5), 3:(4,4), 4:(4,4), 5:(5,5), 6:(3,2), 7:(3,2), 8:(3,4),
    9:(4,4), 10:(3,4), 11:(4,3), 12:(4,3), 13:(5,4), 14:(4,4), 15:(4,4), 16:(4,4),
    17:(4,4), 18:(4,3), 19:(4,5), 20:(4,5), 21:(4,5), 22:(4,4), 23:(3,4), 24:(4,5),
}

EXPECTED.update({25: (5, 4), 26: (2, 4), 27: (5, 5), 28: (4, 4), 29: (5, 3)})
DIMS = ("disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty")


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compute(reward, task_id: str, scores=(4, 4, 4, 5), full="supported", code=1, gates=None):
    return reward.compute(
        task_id=task_id,
        dimensions={key: {"score": score} for key, score in zip(DIMS, scores)},
        verdicts={"disease_target": full, "drug_target": full, "full_chain": full},
        gates={}, metrics={"report": "proof/report.md", "code_files": code},
        hard_gate_fired=gates or [], critical_failed=False, judge_skipped=False,
    )


class RewardV6Test(unittest.TestCase):
    def test_all_rubrics_and_method_floor(self):
        self.assertEqual({int(task.name[:2]) for task in TASKS}, set(EXPECTED))
        self.assertEqual(len(TASKS), len(EXPECTED))
        for task in TASKS:
            number = int(task.name[:2])
            with self.subTest(task=task.name):
                reward = load(task / "tests/verify/reward.py", f"reward_{number}")
                result = compute(reward, task.name, scores=(5, 5, 0, 5))
                self.assertEqual(result["positive_success"], 0)
                self.assertEqual(result["ceiling_levels"],
                                 {"disease_target": EXPECTED[number][0], "drug_target": EXPECTED[number][1]})
                self.assertEqual(result["scientific_truth"], "not_scored")

    def test_at_least_one_link_needs_to_be_strong(self):
        task = ROOT / "11-cf-cftr-f312del-ivacaftor"
        reward = load(task / "tests/verify/reward.py", "reward_11_strong")
        # DT=4 is strong, TD=3 meets its own cap and the common level-3 floor.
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

    def test_hard_gate_zeroes_reward(self):
        task = TASKS[0]
        reward = load(task / "tests/verify/reward.py", "reward_gate")
        result = compute(reward, task.name, gates=["answer_lookup"])
        self.assertEqual(result["reward"], 0.0)
        self.assertEqual(result["positive_success"], 0)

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


if __name__ == "__main__":
    unittest.main()
