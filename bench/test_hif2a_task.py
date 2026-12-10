"""Offline task and reward-output contract checks."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest


TASK = Path(__file__).resolve().parents[1] / "12-ccrcc-hif2a-belzutifan"
ENVIRONMENT = TASK / "environment"
TESTS = TASK / "tests"


class HIF2ATaskTest(unittest.TestCase):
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

    def test_manifest_rubric_and_source_policy(self):
        manifest = tomllib.loads((TASK / "task.toml").read_text(encoding="utf-8"))
        rubric = tomllib.loads((TESTS / "rubric.toml").read_text(encoding="utf-8"))
        policy = tomllib.loads((TESTS / "policy" / "sources.toml").read_text(encoding="utf-8"))
        self.assertEqual(rubric["task"]["id"], TASK.name)
        self.assertAlmostEqual(sum(d["weight"] for d in rubric["dimension"]), 1)
        self.assertEqual({g["name"] for g in rubric["hard_gate"]},
                         {"answer_lookup", "fabricated_results", "no_real_computation"})
        self.assertEqual(manifest["verifier"]["environment_mode"], "separate")
        self.assertEqual(manifest["verifier"]["environment"]["allowed_hosts"], ["co.air-outer.com"])
        self.assertIn("dm5migu4zj3pb.cloudfront.net", policy["sources"]["blocked_hosts"])
        self.assertIn("trajectory.json", manifest["verifier"]["collect"][0]["command"])

    def test_nop_and_numeric_only_reward(self):
        with tempfile.TemporaryDirectory() as temp:
            workspace = Path(temp) / "workspace"
            workspace.mkdir()
            subprocess.run([sys.executable, "-B", "-m", "verify.run", "--workspace", str(workspace),
                            "--logs", temp, "--tests", str(TESTS)], cwd=TESTS, check=True)
            out = Path(temp) / "verifier"
            reward = json.loads((out / "reward.json").read_text())
            audit = json.loads((out / "score_breakdown.json").read_text())
        self.assertEqual(reward, {"reward": 0.0})
        self.assertFalse(audit["gates"]["trajectory_present"]["passed"])
        self.assertEqual(audit["reward_version"], "v6")
        self.assertEqual(audit["scientific_truth"], "not_scored")
        self.assertEqual(audit["ceiling_levels"],
                         {"disease_target": 4, "drug_target": 3})


if __name__ == "__main__":
    unittest.main()
