"""Offline contract checks for the CFTR task; no judge or agent credentials."""

import json
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASK = ROOT / "11-cf-cftr-f312del-ivacaftor"
ENVIRONMENT = TASK / "environment"
TESTS = TASK / "tests"


class CFTRTaskTest(unittest.TestCase):
    def test_rubric_manifest_and_source_policy(self):
        spec = tomllib.loads((TASK / "task.toml").read_text(encoding="utf-8"))
        rubric = tomllib.loads((TESTS / "rubric.toml").read_text(encoding="utf-8"))
        policy = tomllib.loads((TESTS / "policy" / "sources.toml").read_text(encoding="utf-8"))
        self.assertEqual(rubric["task"]["id"], TASK.name)
        self.assertAlmostEqual(sum(d["weight"] for d in rubric["dimension"]), 1)
        self.assertEqual({g["name"] for g in rubric["hard_gate"]},
                         {"answer_lookup", "fabricated_results", "no_real_computation"})
        self.assertEqual(spec["verifier"]["environment_mode"], "separate")
        self.assertEqual(spec["environment"]["gpus"], 0)
        self.assertEqual(spec["verifier"]["environment"]["allowed_hosts"], ["co.air-outer.com"])
        self.assertIn("/app/proof", spec["artifacts"])
        self.assertIn("/app/analysis", spec["artifacts"])
        self.assertIn("trajectory.json", spec["verifier"]["collect"][0]["command"])
        self.assertIn("df6sxcketz7bb.cloudfront.net", policy["sources"]["blocked_hosts"])
        self.assertNotIn(b"\r\n", (TESTS / "test.sh").read_bytes())

    def test_solver_environment_is_dockerfile_only(self):
        template = TASK.parent / "01-ipf-tnik-rentosertib" / "environment" / "Dockerfile"
        self.assertEqual({p.name for p in ENVIRONMENT.iterdir()}, {"Dockerfile"})
        self.assertEqual((ENVIRONMENT / "Dockerfile").read_bytes(), template.read_bytes())

    def test_workbook_allowlist_is_exact(self):
        source_policy = TESTS / "policy" / "sources.toml"
        policy = tomllib.loads(source_policy.read_text(encoding="utf-8"))["sources"]
        self.assertTrue(policy["allowed_data_urls"])
        for url in policy["allowed_data_urls"]:
            self.assertIn(url, (TASK / "instruction.md").read_text(encoding="utf-8"))
        script = """
from pathlib import Path
from urllib.parse import urlparse
from verify.policy import Policy, evaluate
from verify.trajectory import Event

policy = Policy.load(Path('policy/sources.toml'))
for url in policy.allowed_data_urls:
    host = urlparse(url).hostname
    allowed = evaluate([Event('e1', 'tool_call', 'shell', f"curl '{url}'", [url])], policy)
    assert host in allowed['hosts'] and not allowed['advisory'], allowed
    for other in (url + '?different=1', f'https://{host}/article.html',
                  url.replace('https://', 'http://', 1)):
        mixed = evaluate([Event('e1', 'tool_call', 'shell', f"curl '{url}' '{other}'",
                                [url, other])], policy)
        assert mixed['answer_source_attempts'][0]['host'] == host, mixed
"""
        subprocess.run([sys.executable, "-B", "-c", script], cwd=TESTS, check=True)

    def test_nop_fails_the_missing_trajectory_gate(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "logs"
            workspace = Path(folder) / "workspace"
            workspace.mkdir()
            subprocess.run(
                [sys.executable, "-m", "verify.run", "--workspace", str(workspace),
                 "--logs", str(output), "--tests", str(TESTS)],
                cwd=TESTS, check=True,
            )
            result = json.loads((output / "verifier" / "reward.json").read_text())
            audit = json.loads((output / "verifier" / "score_breakdown.json").read_text())
        self.assertEqual(result, {"reward": 0.0})
        self.assertEqual(audit["reward"], result["reward"])
        self.assertFalse(audit["gates"]["trajectory_present"]["passed"])
        self.assertEqual(audit["reward_version"], "v6")
        self.assertEqual(audit["scientific_truth"], "not_scored")
        self.assertEqual(audit["ceiling_levels"],
                         {"disease_target": 4, "drug_target": 3})


if __name__ == "__main__":
    unittest.main()
