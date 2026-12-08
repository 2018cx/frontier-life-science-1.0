"""Offline contract checks for the CFTR task; no judge or agent credentials."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import tomllib
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASK = ROOT / "11-cf-cftr-f312del-ivacaftor"
DATA = TASK / "environment" / "data"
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

    def test_checksum_and_solver_inputs(self):
        checksums = (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines()
        filenames = set()
        for line in checksums:
            digest, name = line.split("  ")
            filenames.add(name)
            self.assertEqual(hashlib.sha256((DATA / name).read_bytes()).hexdigest(), digest)
        self.assertEqual(filenames | {"README.md", "SHA256SUMS"}, {item.name for item in DATA.iterdir()})
        self.assertEqual(len(checksums), 7)
        for filename in ("6O2P.cif", "6MSM.cif"):
            document = (DATA / filename).read_text(encoding="ascii")
            self.assertIn("_atom_site.Cartn_x", document)
            self.assertNotIn("_citation.", document)
        with (DATA / "airway_transport.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(Counter(row["genotype"] for row in rows),
                         {"F312del/F508del": 3, "F508del/WT": 3, "WT/WT": 12})
        with (DATA / "ivacaftor_patches.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 60)
        for endpoint in ("amplitude_pa", "open_probability"):
            self.assertEqual(Counter(row["ivacaftor_nm"] for row in rows if row["endpoint"] == endpoint),
                             {"0": 8, "10": 5, "100": 8, "1000": 6, "10000": 3})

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
        self.assertEqual(audit["expected_verdicts"],
                         {"disease_target": "supported", "drug_target": "inconclusive",
                          "full_chain": "inconclusive"})


if __name__ == "__main__":
    unittest.main()
