"""Offline task and reward-output contract checks."""

from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest


TASK = Path(__file__).resolve().parents[1] / "12-ccrcc-hif2a-belzutifan"
DATA = TASK / "environment" / "data"
TESTS = TASK / "tests"


class HIF2ATaskTest(unittest.TestCase):
    def test_input_provenance_and_counts(self):
        checks = dict(reversed(row.split("  ")) for row in (DATA / "SHA256SUMS").read_text().splitlines())
        self.assertEqual(set(checks) | {"README.md", "SHA256SUMS"}, {p.name for p in DATA.iterdir()})
        for name, digest in checks.items():
            self.assertEqual(hashlib.sha256((DATA / name).read_bytes()).hexdigest(), digest)
        for name, count in (("colony_growth.csv", 36), ("socs3_expression.csv", 24),
                            ("tumor_drug_qpcr.csv", 125), ("tcell_drug_qpcr.csv", 168)):
            with (DATA / name).open(newline="", encoding="ascii") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), count)
            if name == "colony_growth.csv":
                self.assertEqual(Counter(r["cell_line"] for r in rows), {"786-O": 12, "A498": 12, "UMRC2": 12})
        for name, species in (("7W80.cif", "Mus musculus"), ("3F1O.cif", "Homo sapiens")):
            contents = (DATA / name).read_text(encoding="ascii")
            self.assertIn(species, contents)
            self.assertIn("_atom_site.Cartn_x", contents)
            self.assertNotIn("_citation.", contents)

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
        self.assertEqual(audit["expected_verdicts"],
                         {"disease_target": "supported", "drug_target": "inconclusive", "full_chain": "inconclusive"})


if __name__ == "__main__":
    unittest.main()
