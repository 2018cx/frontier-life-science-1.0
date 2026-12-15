"""Check the released verdicts and paired results offline with Python 3.11+."""
import argparse
import csv
import hashlib
import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "01-ipf-tnik-rentosertib" / "tests"))
from verify import freehand_judge, gates, reward  # noqa: E402


def verify_extension(trial, record):
    """Compare recovered or newly released inputs with the pinned rollout bundle."""
    files = {}
    for path in trial.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(trial).as_posix()
        name = ("analysis/" + relative[5:] if relative.startswith("code/")
                else "proof/" + relative)
        data = path.read_bytes().replace(b"\r\n", b"\n")
        files[name] = hashlib.sha256(data).hexdigest()
    assert files["proof/trajectory.json"] == record["trajectory_sha256"]
    assert files["proof/report.md"] == record["report_sha256"]
    digest = hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
    assert digest == record["submission"], trial


def verify_row(row, record, bundle):
    task = row["task"]
    agent = row["agent"]
    assert task.startswith(record["trial"].split("__")[0])
    extension = int(task[:2]) >= 25
    if extension:
        assert agent == "doubao"
    if extension and bundle is None:
        # The PR base lacks the extension bundle. Use the recorded delivery
        # count for the offline calculation. --rollouts verifies the files.
        code = int(row["code_files"])
        assert code > 0 and record["report_sha256"] and record["trajectory_sha256"]
    else:
        trial = (bundle if extension else ROOT / "rollouts") / agent / record["trial"]
        if extension:
            verify_extension(trial, record)
        assert (trial / "trajectory.json").stat().st_size > 0
        assert (trial / "report.md").stat().st_size >= gates.REPORT_MIN_BYTES
        code = sum(f.is_file() and f.suffix in gates.CODE_SUFFIXES
                   for f in (trial / "code").rglob("*"))
    assert code == int(row["code_files"])
    assert record["samples"] == 1 and record["calls"] == int(row["calls"])
    assert record["analysis_files_read"] == int(row["analysis_files_read"])
    verdict = freehand_judge.normalize(record["verdict"])
    for name, item in verdict["dimensions"].items():
        assert item["score"] == float(row["dim_" + name])
    for name, item in verdict["hard_gates"].items():
        assert int(item["triggered"]) == int(row["gate_" + name])
    fired = [k for k, v in verdict["hard_gates"].items() if v["triggered"]]
    result = reward.compute(
        task_id=task, dimensions=verdict["dimensions"], verdicts=verdict["verdicts"],
        gates={}, metrics={"report": "proof/report.md", "code_files": code},
        hard_gate_fired=fired, critical_failed=False, judge_skipped=False,
    )
    assert result["reward"] == float(row["reward"])
    for key in ("positive_success", "calibrated_open_success"):
        assert result[key] == int(row[key])
    full = verdict["verdicts"]["full_chain"]
    assert full == row["full_chain_verdict"]
    assert int(row["strict"]) == int(result["positive_success"] and full == "supported")
    assert (row["comparison_eligible"] == "True") == (int(task[:2]) <= 24 and task[:2] not in {"07", "20"})


def main():
    if not __debug__:
        raise SystemExit("Run without -O so all checks are active")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rollouts", type=Path, help="Pinned dev0.1 rollouts directory")
    bundle = parser.parse_args().rollouts
    if bundle is None:
        print("Using recorded delivery for 25-33. Supply --rollouts for file checks.")
    with (HERE / "scores.csv").open(encoding="utf-8", newline="") as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 112
    inputs = {}
    for judge, model in (("kimi", "Kimi-K3.1-Pro"), ("glm", "GLM-5.3")):
        data = (HERE / (judge + ".jsonl")).read_bytes().splitlines()
        selected = [r for r in rows if r["judge"] == judge]
        assert len(selected) == len(data) == 56
        seen = set()
        scores = {"step5": {}, "doubao": {}}
        for row, line in zip(selected, data):
            record = json.loads(line)
            assert record["model"] == model
            verify_row(row, record, bundle)
            key = row["agent"], row["task"]
            assert key not in seen
            seen.add(key)
            fingerprint = tuple(record[k] for k in
                                ("trial", "submission", "rubric", "prompt", "viewer"))
            assert inputs.setdefault(key, fingerprint) == fingerprint
            if row["comparison_eligible"] == "True":
                scores[key[0]][key[1]] = float(row["reward"])
        for agent, expected in (("step5", set(range(1, 25)) - {7}), ("doubao", set(range(1, 34)))):
            assert {int(t[:2]) for a, t in seen if a == agent} == expected
            values = [float(r["reward"]) for r in selected if r["agent"] == agent]
            print(model, agent, "all available", len(values), round(statistics.mean(values), 5))
        step, doubao = scores["step5"], scores["doubao"]
        assert len(inputs) == 56 and len(step) == 22 and step.keys() == doubao.keys()
        wins = sum(doubao[k] > step[k] for k in step)
        ties = sum(doubao[k] == step[k] for k in step)
        print(model, "Step-5", round(statistics.mean(step.values()), 5),
              "Doubao", round(statistics.mean(doubao.values()), 5),
              "Doubao W/T/L", wins, ties, len(step) - wins - ties)


if __name__ == "__main__":
    main()
