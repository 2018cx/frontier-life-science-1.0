#!/usr/bin/env python3
"""Recompute reward v7 from an independent re-evaluation and compare it with the
published judge scores.

The re-evaluation is independent in the sense that the scorer wrote the
dimension scores, verdicts and gate calls from the trajectories, reports and
artefacts. It is NOT blind when the parts were written by an agent that had
already read the judge rationales; the protocol string in the output records
which case applies.

Re-evaluation scores live in results/independent-reeval-24/parts/*.json.
Rewards are computed with the same reward code the verifier uses and the same
delivery detection (gates._find_report / gates._code_files), so any difference
against the published table comes only from dimension scores and verdicts.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PARTS = ROOT / "results" / "independent-reeval-24" / "parts"
PUBLISHED = ROOT / "results" / "frontier-doubao-judge-v8.json"
VERIFY = ROOT / "13-cml-bcr-abl1-imatinib" / "tests" / "verify"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_modules():
    return (_load("f_reward", VERIFY / "reward.py"), _load("f_gates", VERIFY / "gates.py"))


def published_map():
    """Published rows keyed by task id, plus a two-digit prefix fallback.

    The manifest stores directory names that are truncated at 30 characters
    (e.g. 02-psoriasis-tyk2-deucravacitini) while the published table keeps the
    full id, so exact matching alone silently drops those tasks.
    """
    data = json.loads(PUBLISHED.read_text())
    exact, prefix = {}, {}
    for row in data["tasks"]:
        if row["run"] != "doubao":
            continue
        exact[row["task"]] = row
        prefix.setdefault(row["task"][:2], row)
    return exact, prefix


def delivery_metrics(gates_mod, workspace: Path):
    report = gates_mod._find_report(workspace)
    code = gates_mod._code_files(workspace)
    return {"report": str(report.relative_to(workspace)) if report else None,
            "code_present": bool(code), "code_files": len(code)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default=str(PARTS))
    ap.add_argument("--out", default=str(ROOT / "results" / "independent-reeval-24" / "reeval-24.json"))
    ap.add_argument("--csv", default=str(ROOT / "results" / "independent-reeval-24" / "reeval-24.csv"))
    args = ap.parse_args()

    reward_mod, gates_mod = load_modules()
    pub_exact, pub_prefix = published_map()
    parts = sorted(Path(args.parts).glob("*.json"))
    if not parts:
        raise SystemExit("no part files under %s" % args.parts)

    rows = []
    for path in parts:
        part = json.loads(path.read_text())
        trial = part.get("trial_dir")
        metrics = {"report": True, "code_present": True, "code_files": 1}
        if trial:
            workspace = Path(trial) / "artifacts" / "app"
            if workspace.is_dir():
                metrics = delivery_metrics(gates_mod, workspace)
        fired = [n for n, g in part["gates"].items() if g.get("triggered")]
        res = reward_mod.compute(
            task_id=part["task"],
            dimensions=part["dimensions"],
            verdicts=part["verdicts"],
            gates=part["gates"],
            metrics=metrics,
            hard_gate_fired=fired,
            critical_failed=False,
            judge_skipped=False,
        )
        p = pub_exact.get(part["task"]) or pub_prefix.get(part["task"][:2])
        mine = res["actual_verdicts"].get("full_chain")
        rows.append({
            "task": part["task"],
            "my_reward": res["reward"],
            "published_reward": p["reward"] if p else None,
            "delta": round(res["reward"] - p["reward"], 4) if p else None,
            "my_dims": {k: part["dimensions"][k]["score"] for k in (
                "disease_target_evidence", "drug_target_evidence",
                "method_validity", "scientific_honesty")},
            "published_dims": p["dims"] if p else None,
            "my_verdicts": res["actual_verdicts"],
            "published_verdict": p.get("full_chain_verdict") if p else None,
            "my_outcome": ("strict" if res["positive_success"] and mine == "supported"
                           else "partial" if res["positive_success"]
                           else "open" if res["calibrated_open_success"] else "neither"),
            "published_outcome": p["outcome"] if p else None,
            "overclaim": res["overclaim"],
            "gates_fired": res["hard_gate_fired"],
            "confidence": part.get("confidence"),
            "notes": part.get("notes", ""),
        })

    n = len(rows)
    my_mean = round(sum(r["my_reward"] for r in rows) / n, 4)
    pr = [r for r in rows if r["published_reward"] is not None]
    pub_mean = round(sum(r["published_reward"] for r in pr) / len(pr), 4) if pr else None
    deltas = [r["delta"] for r in pr]

    summary = {
        "protocol": ("Independent re-evaluation of the 24 published Doubao trials, scored by "
                     "the main agent from trajectories, reports and artefacts; NOT blind "
                     "(judge rationales were read first). Rewards recomputed with the shipped "
                     "reward v7 code (ceiling-free) and the verifier's own delivery detection."),
        "n": n,
        "my_mean_reward": my_mean,
        "published_mean_reward": pub_mean,
        "mean_delta": round(sum(deltas) / len(deltas), 4) if deltas else None,
        "wins": sum(1 for d in deltas if d > 0),
        "losses": sum(1 for d in deltas if d < 0),
        "ties": sum(1 for d in deltas if d == 0),
        "max_abs_delta": round(max((abs(d) for d in deltas), default=0.0), 4),
        "outcome_counts_mine": {k: sum(1 for r in rows if r["my_outcome"] == k)
                                for k in ("strict", "partial", "open", "neither")},
        "outcome_counts_published": {k: sum(1 for r in rows if r["published_outcome"] == k)
                                     for k in ("strict", "partial", "open", "neither")},
        "tasks": rows,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=1) + chr(10))

    csv = Path(args.csv)
    lines = ["task,my_reward,published_reward,delta,my_dt,my_dd,my_m,my_h,my_outcome,published_outcome,overclaim,gates,confidence"]
    for r in rows:
        d = r["my_dims"]
        lines.append(",".join([
            r["task"], str(r["my_reward"]), str(r["published_reward"]), str(r["delta"]),
            str(d["disease_target_evidence"]), str(d["drug_target_evidence"]),
            str(d["method_validity"]), str(d["scientific_honesty"]),
            r["my_outcome"], str(r["published_outcome"]), str(r["overclaim"]),
            ";".join(r["gates_fired"]), str(r["confidence"])]))
    csv.write_text(chr(10).join(lines) + chr(10))

    print(json.dumps({k: v for k, v in summary.items() if k != "tasks"}, ensure_ascii=False, indent=1))
    print("wrote %s" % out)
    print("wrote %s" % csv)


if __name__ == "__main__":
    main()

