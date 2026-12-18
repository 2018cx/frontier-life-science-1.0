import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

from prepare_docking import prepare

ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def execute(work_directory):
    work = Path(work_directory).resolve()
    prepare(work)
    pocket = json.loads((work / "pocket.json").read_text())
    records = []
    for name in ["reference_3JD", "CVL218"]:
        command = [
            str(ROOT / "analysis/vina"), "--receptor", str(work / "receptor.pdbqt"),
            "--ligand", str(work / f"{name}.pdbqt"), "--center_x", str(pocket["center"][0]),
            "--center_y", str(pocket["center"][1]), "--center_z", str(pocket["center"][2]),
            "--size_x", "22", "--size_y", "22", "--size_z", "22", "--seed", "7181456",
            "--exhaustiveness", "24", "--num_modes", "9", "--cpu", "4",
            "--out", str(work / f"{name}_poses.pdbqt"),
        ]
        print("RUN", " ".join(command), flush=True)
        completed = subprocess.run(command, capture_output=True, text=True, timeout=600)
        (work / f"{name}_command.json").write_text(json.dumps(command, indent=2))
        (work / f"{name}_vina.log").write_text(completed.stdout + completed.stderr)
        print(completed.stdout + completed.stderr, flush=True)
        completed.check_returncode()
        scores = [float(value) for value in re.findall(
            r"REMARK VINA RESULT:\s+([-\d.]+)", (work / f"{name}_poses.pdbqt").read_text()
        )]
        assert len(scores) == 9
        records.append({"name": name, "return_code": completed.returncode, "scores": scores,
                        "pose_sha256": digest(work / f"{name}_poses.pdbqt")})
    (work / "vina_runs.json").write_text(json.dumps(records, indent=2))


def verify(work_directory):
    work = Path(work_directory).resolve()
    results = json.loads((work / "vina_runs.json").read_text())
    expected_top_scores = {"reference_3JD": -10.729, "CVL218": -9.509}
    manifest = {}
    for record in results:
        name = record["name"]
        assert record["return_code"] == 0
        pose = work / f"{name}_poses.pdbqt"
        assert digest(pose) == record["pose_sha256"]
        scores = [float(value) for value in re.findall(
            r"REMARK VINA RESULT:\s+([-\d.]+)", pose.read_text()
        )]
        assert len(scores) == 9 and scores[0] == expected_top_scores[name]
        manifest[name] = {"scores": scores, "pose_sha256": record["pose_sha256"]}
    receptor_lines = (work / "receptor.pdbqt").read_text().splitlines()
    receptor_atoms = [line for line in receptor_lines if line.startswith(("ATOM", "HETATM"))]
    assert len(receptor_atoms) == 5549
    manifest["receptor_atoms"] = len(receptor_atoms)
    print(json.dumps(manifest, indent=2))
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Predetermined-seed rigid receptor docking in human PARP1 4R6E")
    parser.add_argument("--output-dir", default=str(ROOT / "analysis/docking_reproduction"),
                        help="Scratch output directory; never defaults to the preserved final outputs")
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    arguments = parser.parse_args()
    if arguments.verify_only:
        verify(arguments.output_dir)
    elif arguments.prepare_only:
        prepare(arguments.output_dir)
    else:
        execute(arguments.output_dir)
