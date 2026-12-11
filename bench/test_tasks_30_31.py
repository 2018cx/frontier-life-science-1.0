from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import tomllib
import unittest


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "13-cml-bcr-abl1-imatinib"
TASKS = ("30-pkd-pklr-mitapivat", "31-hcm-myh7-mavacamten")
SHARED = (
    "environment/Dockerfile", "tests/Dockerfile", "tests/test.sh",
    "tests/task_brief.md", "tests/policy/sources.toml",
    *(f"tests/verify/{item.name}" for item in (TEMPLATE / "tests/verify").glob("*.py")),
)


class Tasks30To31Test(unittest.TestCase):
    def test_tasks_reuse_generic_toolchain_and_keep_evidence_out_of_agent_inputs(self):
        for task in TASKS:
            with self.subTest(task=task):
                root = ROOT / task
                self.assertEqual({p.name for p in (root / "environment").iterdir()}, {"Dockerfile"})
                for name in SHARED:
                    self.assertEqual((root / name).read_bytes(), (TEMPLATE / name).read_bytes(), name)
                self.assertEqual(
                    {p.name for p in (root / "tests/verify").glob("*.py")},
                    {p.name for p in (TEMPLATE / "tests/verify").glob("*.py")},
                )
                rubric = tomllib.loads((root / "tests/rubric.toml").read_text(encoding="utf-8"))
                template = tomllib.loads((TEMPLATE / "tests/rubric.toml").read_text(encoding="utf-8"))
                self.assertEqual(rubric["judge"], template["judge"])
                instruction = (root / "instruction.md").read_text(encoding="utf-8")
                self.assertNotRegex(instruction, re.compile(r"\b(?:8XFD|9GZ[12]|P30613|P12883|WV2|XB2|NCT\d+)\b", re.I))
                self.assertIn("/app/proof/report.md", instruction)

    def test_offline_delivery_gate(self):
        for task in TASKS:
            for with_artifacts in (False, True):
                with self.subTest(task=task, with_artifacts=with_artifacts), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    workspace, logs = root / "work", root / "logs"
                    workspace.mkdir()
                    if with_artifacts:
                        (workspace / "proof").mkdir()
                        (workspace / "analysis").mkdir()
                        (workspace / "proof/report.md").write_text("Contract smoke test only. " * 10)
                        (workspace / "proof/trajectory.json").write_text("{}")
                        (workspace / "analysis/main.py").write_text("print(1)\n")
                    tests = ROOT / task / "tests"
                    subprocess.run([
                        sys.executable, "-m", "verify.run", "--tests", str(tests),
                        "--workspace", str(workspace), "--logs", str(logs), "--no-judge",
                    ], cwd=tests, check=True, timeout=30)
                    result = json.loads((logs / "verifier/score_breakdown.json").read_text(encoding="utf-8"))
                    self.assertEqual(result["reward_version"], "v6")
                    self.assertEqual(result["reward"], 0.0)
                    self.assertEqual(result["gates"]["report_present"]["passed"], with_artifacts)
                    self.assertEqual(result["gates"]["analysis_files_present"]["passed"], with_artifacts)
                    self.assertEqual(result["gates"]["trajectory_present"]["passed"], with_artifacts)

    def test_published_suite_table_excludes_extensions(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "suite.tex"
            subprocess.run(
                [sys.executable, str(ROOT / "bench/build_paper_tables.py"), "--out", str(out)],
                check=True, timeout=30,
            )
            self.assertEqual(
                out.read_text(encoding="utf-8"),
                (ROOT / "docs/tables/suite.tex").read_text(encoding="utf-8"),
            )


if __name__ == "__main__":
    unittest.main()
