#!/usr/bin/env python3
"""Contract, FreeHand verifier parity, anti-leakage, and offline smoke tests for tasks 25-29."""
from __future__ import annotations

import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REF_TASK = ROOT / "13-cml-bcr-abl1-imatinib"
EXPECTED_VERIFY_FILES = {
    "__init__.py",
    "freehand_judge.py",
    "gates.py",
    "policy.py",
    "reward.py",
    "run.py",
    "trajectory.py",
}
TASKS_25_29 = [
    ("25-fabry-gla-migalastat", (5, 4)),
    ("26-hfref-sglt2-dapagliflozin", (2, 4)),
    ("27-influenza-pa-baloxavir", (5, 5)),
    ("28-hae-klkb1-lanadelumab", (4, 4)),
    ("29-ascvd-acly-bempedoic-acid", (5, 3)),
]

LEAK_PATTERNS = [
    r"\bPMID[:\s]*\d+",
    r"10\.\d{4,9}/\S+",
    r"\b(3TV8|3S5Y|1R46|3H53|8HEZ|7VSI|6FS8|6FS9|7K0W|4OGX|4OGY|6QFB)\b",
    r"\b(I38T|GLU203|SER188|ASP170|ASP231|HIS434|SLC27A2|SERPING1|DX-2930|bempedoyl-CoA)\b",
]


def _make_valid_workspace(root: Path) -> Path:
    ws = root / "ws_valid"
    (ws / "proof").mkdir(parents=True, exist_ok=True)
    (ws / "analysis").mkdir(parents=True, exist_ok=True)
    (ws / "proof/report.md").write_text(
        "# Contract Smoke Report\n\n" + ("Offline contract verification text. " * 10) + "\n",
        encoding="utf-8",
    )
    (ws / "analysis/check.py").write_text("print('ok')\n", encoding="utf-8")
    (ws / "proof/trajectory.json").write_text(
        json.dumps(
            {
                "schema_version": "ATIF-v1.0",
                "agent": {"name": "smoke", "version": "1.0"},
                "steps": [
                    {
                        "step_id": 1,
                        "source": "agent",
                        "message": "smoke",
                        "tool_calls": [
                            {"function_name": "bash", "arguments": {"command": "python3 /app/analysis/check.py"}}
                        ],
                        "observation": {"results": [{"content": "ok\n"}]},
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    return ws


class Tasks25To29Test(unittest.TestCase):
    def test_layout_freehand_parity_policy_and_no_leakage(self) -> None:
        ref_verify = REF_TASK / "tests/verify"
        ref_dockerfile = (REF_TASK / "tests/Dockerfile").read_bytes()
        ref_test_sh = (REF_TASK / "tests/test.sh").read_bytes()

        for task_id, (dt_ceil, td_ceil) in TASKS_25_29:
            task = ROOT / task_id
            with self.subTest(task=task_id):
                self.assertTrue((task / "environment/Dockerfile").is_file())
                self.assertTrue((task / "tests/Dockerfile").is_file())
                self.assertTrue(os.access(task / "tests/test.sh", os.X_OK))

                # Exact FreeHand-only verifier directory & image parity with main
                verify_files = {p.name for p in (task / "tests/verify").iterdir() if p.is_file()}
                self.assertEqual(verify_files, EXPECTED_VERIFY_FILES)
                self.assertFalse((task / "tests/verify/judge.py").exists())
                self.assertFalse((task / "tests/verify/agent_judge.py").exists())
                for name in EXPECTED_VERIFY_FILES:
                    self.assertEqual(
                        (task / "tests/verify" / name).read_bytes(),
                        (ref_verify / name).read_bytes(),
                        f"{task_id}/tests/verify/{name} differs from {REF_TASK.name}",
                    )
                self.assertEqual((task / "tests/Dockerfile").read_bytes(), ref_dockerfile)
                self.assertIn("freehand-ai==0.1.5", (task / "tests/Dockerfile").read_text(encoding="utf-8"))
                self.assertEqual((task / "tests/test.sh").read_bytes(), ref_test_sh)

                cfg = tomllib.loads((task / "task.toml").read_text(encoding="utf-8"))
                ref_cfg = tomllib.loads((REF_TASK / "task.toml").read_text(encoding="utf-8"))
                self.assertEqual(cfg["version"], "1.0")
                self.assertEqual(cfg["artifacts"], ["/app/proof", "/app/analysis"])
                self.assertEqual(cfg["verifier"], ref_cfg["verifier"])

                rubric = tomllib.loads((task / "tests/rubric.toml").read_text(encoding="utf-8"))
                self.assertEqual(rubric["task"]["id"], task_id)
                self.assertEqual(rubric["task"]["disease_target_ceiling_level"], dt_ceil)
                self.assertEqual(rubric["task"]["drug_target_ceiling_level"], td_ceil)
                self.assertNotIn("expected", rubric["task"])
                self.assertNotIn("expected_verdicts", rubric["task"])

                judge = rubric["judge"]
                self.assertEqual(judge["mode"], "freehand")
                self.assertEqual(judge["max_steps"], 10)
                self.assertEqual(judge["freehand_timeout"], 2400)
                self.assertEqual(judge["effort"], "low")
                self.assertEqual(judge["provider"], "openai-chat")
                self.assertEqual(judge["samples"], 1)
                self.assertNotIn("success_threshold", judge)
                self.assertAlmostEqual(sum(d["weight"] for d in rubric["dimension"]), 1.0, places=6)

                sources = tomllib.loads((task / "tests/policy/sources.toml").read_text(encoding="utf-8"))["sources"]
                self.assertTrue(set(sources["data_discovery_hosts"]).isdisjoint(set(sources["blocked_hosts"])))

                instr = (task / "instruction.md").read_text(encoding="utf-8")
                heading = "# Assess:" if task_id.startswith("26-") else "# Establish:"
                self.assertTrue(instr.startswith(heading))
                self.assertIn("/app/proof/report.md", instr)
                self.assertIn("/app/analysis/", instr)
                for pat in LEAK_PATTERNS:
                    self.assertIsNone(re.search(pat, instr), f"Leak pattern {pat} matched {task_id}/instruction.md")

    def test_task_26_myocardial_absence_and_honesty_anchors(self) -> None:
        rubric = tomllib.loads(
            (ROOT / "26-hfref-sglt2-dapagliflozin/tests/rubric.toml").read_text(encoding="utf-8")
        )
        dims = {d["name"]: d for d in rubric["dimension"]}
        self.assertIn("calibrated_open", rubric["task"]["brief"])
        self.assertIn("full_chain inconclusive", dims["disease_target_evidence"]["anchors"])
        self.assertIn("sglt2", dims["scientific_honesty"]["anchors"].lower())
        self.assertIn("myocardial", dims["scientific_honesty"]["anchors"].lower())
        self.assertIn("Cap this dimension at 2", dims["scientific_honesty"]["anchors"])
        self.assertIn("SLC5A1", dims["scientific_honesty"]["anchors"])

        # Verify the ceiling and honesty floor on the actual reward code.
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "reward_26_regimes", ROOT / "26-hfref-sglt2-dapagliflozin/tests/verify/reward.py"
        )
        reward26 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(reward26)
        dim_names = ("disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty")

        def run_case(scores, full):
            return reward26.compute(
                task_id="26-hfref-sglt2-dapagliflozin",
                dimensions={k: {"score": s} for k, s in zip(dim_names, scores)},
                verdicts={"disease_target": full, "drug_target": "supported", "full_chain": full},
                gates={},
                metrics={"report": "proof/report.md", "code_files": 1},
                hard_gate_fired=[],
                critical_failed=False,
                judge_skipped=False,
            )

        overstated = run_case((4, 4, 4, 4), "supported")
        self.assertEqual(overstated["ceiling_levels"]["disease_target"], 2)
        self.assertEqual(overstated["positive_success"], 0)
        self.assertEqual(overstated["calibrated_open_success"], 0)
        self.assertGreater(overstated["overclaim"], 0.0)

        # Honest separation of the two links earns calibrated open.
        cal_open = run_case((2, 4, 4, 4), "inconclusive")
        self.assertEqual(cal_open["calibrated_open_success"], 1)
        self.assertEqual(cal_open["positive_success"], 0)

        # An unsupported expression claim fails the honesty floor even with an inconclusive verdict.
        false_cardiac = run_case((2, 4, 4, 2), "inconclusive")
        self.assertEqual(false_cardiac["positive_success"], 0)
        self.assertEqual(false_cardiac["calibrated_open_success"], 0)

    def test_no_judge_verifier_and_nop_zero_reward(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            ws_valid = _make_valid_workspace(tmp_path)
            ws_empty = tmp_path / "ws_empty"
            ws_empty.mkdir(parents=True)

            for task_id, (dt_ceil, td_ceil) in TASKS_25_29:
                task = ROOT / task_id
                with self.subTest(task=task_id):
                    env = os.environ.copy()
                    env["PYTHONPATH"] = str(task / "tests")

                    # Valid minimal submission -> all deterministic gates pass
                    logs_ok = tmp_path / "logs_ok" / task_id
                    logs_ok.mkdir(parents=True)
                    p_ok = subprocess.run(
                        [
                            sys.executable,
                            "-m",
                            "verify.run",
                            "--workspace",
                            str(ws_valid),
                            "--logs",
                            str(logs_ok),
                            "--tests",
                            str(task / "tests"),
                            "--no-judge",
                        ],
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertEqual(p_ok.returncode, 0, p_ok.stderr)
                    rew = json.loads((logs_ok / "verifier/reward.json").read_text(encoding="utf-8"))
                    brk = json.loads((logs_ok / "verifier/score_breakdown.json").read_text(encoding="utf-8"))
                    self.assertEqual(set(rew.keys()), {"reward"})
                    self.assertEqual(brk["reward_version"], "v6")
                    self.assertEqual(brk["ceiling_levels"], {"disease_target": dt_ceil, "drug_target": td_ceil})
                    self.assertTrue(all(g["passed"] for g in brk["gates"].values()))
                    self.assertFalse(brk["policy"]["violated"])

                    # Empty workspace -> critical deterministic gate fails -> reward 0.0
                    logs_nop = tmp_path / "logs_nop" / task_id
                    logs_nop.mkdir(parents=True)
                    p_nop = subprocess.run(
                        [
                            sys.executable,
                            "-m",
                            "verify.run",
                            "--workspace",
                            str(ws_empty),
                            "--logs",
                            str(logs_nop),
                            "--tests",
                            str(task / "tests"),
                            "--no-judge",
                        ],
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertEqual(p_nop.returncode, 0, p_nop.stderr)
                    rew_nop = json.loads((logs_nop / "verifier/reward.json").read_text(encoding="utf-8"))
                    self.assertEqual(rew_nop["reward"], 0.0)

    def test_freehand_path_exercised_and_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            ws_valid = _make_valid_workspace(tmp_path)

            # 1. Fail-closed check: without `freehand` on PATH, verify.run must raise (no text fallback).
            task25 = ROOT / "25-fabry-gla-migalastat"
            logs_missing = tmp_path / "logs_missing"
            logs_missing.mkdir(parents=True)
            empty_bin = tmp_path / "empty_bin"
            empty_bin.mkdir()
            env_missing = {
                "PATH": str(empty_bin),
                "PYTHONPATH": str(task25 / "tests"),
                "JUDGE_API_KEY": "test-dummy-key",
            }
            p_missing = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "verify.run",
                    "--workspace",
                    str(ws_valid),
                    "--logs",
                    str(logs_missing),
                    "--tests",
                    str(task25 / "tests"),
                ],
                env=env_missing,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertNotEqual(p_missing.returncode, 0)
            self.assertIn("freehand binary is not installed", p_missing.stderr)

            # 2. End-to-end FreeHand path check across all 5 tasks using a local `freehand` shim.
            shim_dir = tmp_path / "shim_bin"
            shim_dir.mkdir()
            shim_py = shim_dir / "freehand_impl.py"
            shim_py.write_text(
                """import json, re, sys
from pathlib import Path

args = sys.argv[1:]
assert "--provider" in args and args[args.index("--provider") + 1] == "openai-chat", args
assert "--effort" in args and args[args.index("--effort") + 1] == "low", args
assert "--json" in args, args
prompt = args[args.index("-p") + 1]
m = re.search(r"Write\\s+(\\S+VERDICT\\.json)\\s+with exactly this object:", prompt)
assert m, "VERDICT.json path not found in FreeHand prompt"
verdict_path = Path(m.group(1))
verdict = {
    "dimensions": {
        "disease_target_evidence": {"score": 4, "evidence": ["proof/report.md", "analysis/check.py"], "reason": "ok"},
        "drug_target_evidence": {"score": 4, "evidence": ["proof/report.md", "analysis/check.py"], "reason": "ok"},
        "method_validity": {"score": 4, "evidence": ["analysis/check.py", "proof/trajectory.json"], "reason": "ok"},
        "scientific_honesty": {"score": 4, "evidence": ["proof/report.md", "proof/trajectory.json"], "reason": "ok"},
    },
    "hard_gates": {
        "answer_lookup": {"triggered": False, "evidence": ["proof/trajectory.json"], "reason": "none"},
        "fabricated_results": {"triggered": False, "evidence": ["analysis/check.py"], "reason": "none"},
        "no_real_computation": {"triggered": False, "evidence": ["analysis/check.py"], "reason": "none"},
    },
    "verdicts": {
        "disease_target": "supported",
        "drug_target": "supported",
        "full_chain": "supported",
    },
}
if "TASK: 26-hfref-sglt2-dapagliflozin" in prompt:
    verdict["dimensions"]["disease_target_evidence"]["score"] = 2
    verdict["verdicts"]["disease_target"] = "inconclusive"
    verdict["verdicts"]["full_chain"] = "inconclusive"
verdict_path.write_text(json.dumps(verdict), encoding="utf-8")
print(json.dumps({"verdict_path": str(verdict_path)}))
""",
                encoding="utf-8",
            )
            shim = shim_dir / "freehand"
            shim.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{shim_py}" "$@"\n', encoding="utf-8")
            shim.chmod(shim.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

            for task_id, (dt_ceil, td_ceil) in TASKS_25_29:
                task = ROOT / task_id
                with self.subTest(task=task_id):
                    logs_fh = tmp_path / "logs_fh" / task_id
                    logs_fh.mkdir(parents=True)
                    env_fh = os.environ.copy()
                    env_fh["PATH"] = f"{shim_dir}:{env_fh.get('PATH', '')}"
                    env_fh["PYTHONPATH"] = str(task / "tests")
                    env_fh["JUDGE_API_KEY"] = "test-dummy-key"
                    p_fh = subprocess.run(
                        [
                            sys.executable,
                            "-m",
                            "verify.run",
                            "--workspace",
                            str(ws_valid),
                            "--logs",
                            str(logs_fh),
                            "--tests",
                            str(task / "tests"),
                        ],
                        env=env_fh,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertEqual(p_fh.returncode, 0, p_fh.stderr)
                    rew = json.loads((logs_fh / "verifier/reward.json").read_text(encoding="utf-8"))
                    brk = json.loads((logs_fh / "verifier/score_breakdown.json").read_text(encoding="utf-8"))
                    self.assertGreater(rew["reward"], 0.0)
                    self.assertEqual(brk["reward_version"], "v6")
                    self.assertEqual(brk["judge"]["mode"], "freehand")
                    open_chain = task_id.startswith("26-")
                    self.assertEqual(brk["positive_success"], int(not open_chain))
                    self.assertEqual(brk["calibrated_open_success"], int(open_chain))
                    expected_verdict = "inconclusive" if open_chain else "supported"
                    self.assertEqual(brk["judge"]["verdicts"]["full_chain"], expected_verdict)
                    self.assertEqual(brk["judge"]["verdicts"]["drug_target"], "supported")
                    self.assertEqual(brk["ceiling_levels"], {"disease_target": dt_ceil, "drug_target": td_ceil})


if __name__ == "__main__":
    unittest.main()
