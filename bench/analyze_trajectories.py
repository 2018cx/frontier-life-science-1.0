#!/usr/bin/env python3
"""Profile every scored rollout and extract auditable failure events.

This is descriptive infrastructure for the paper's trajectory analysis.  It
does not assign the qualitative bottleneck labels used in the paper; those are
coded after reading the reports and event timelines, and the raw events remain
here so the coding can be checked.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_JSON = ROOT / "docs/assets/trajectory-analysis.json"
OUT_CSV = ROOT / "docs/assets/trajectory-analysis.csv"

TRIALS = [
    "jobs/frontier-codex-step5-v6/01-ipf-tnik-rentosertib__P39MW3q",
    "jobs/frontier-codex-step5-v6/02-psoriasis-tyk2-deucravacitini__hcBz7Tn",
    "jobs/frontier-codex-step5-v6/03-covid-aak1-baricitinib__jpi99Ax",
    "jobs/frontier-codex-step5-v6/04-breast-prmt5-pemrametostat__5rezEHA",
    "jobs/frontier-codex-step5-v6/05-asthma-il4r-dupilumab__PwvZXwL",
    "jobs/frontier-codex-step5-v6/06-alzheimer-gls-crizotinib__WivHDep",
    "jobs/frontier-codex-step5-v6/08-alzheimer-tyk2-deucravacitini__am2mp8A",
    "jobs/frontier-codex-step5-v6/09-mesothelioma-bub1-bay1816032__jWfbw24",
    "jobs/frontier-codex-step5-v6/10-covid-parp1-cvl218__KapuDh5",
    "jobs/frontier-codex-step5-v6/11-cf-cftr-f312del-ivacaftor__jCdWJT3",
    "jobs/frontier-codex-step5-v6/12-ccrcc-hif2a-belzutifan__qp8EmLg",
    "jobs/frontier-codex-step5-v6/13-cml-bcr-abl1-imatinib__LbobPPo",
    "jobs/frontier-codex-step5-v6/14-breast-her2-trastuzumab__LT4J37L",
    "jobs/frontier-codex-step5-v6/15-nsclc-egfr-osimertinib__nwScy3v",
    "jobs/frontier-codex-step5-v6/16-melanoma-braf-vemurafenib__REH2Pdx",
    "jobs/frontier-codex-step5-v6/17-attr-cm-ttr-tafamidis__sfJsPkM",
    "jobs/frontier-codex-step5-v6/18-migraine-cgrp-erenumab__iKwQfrz",
    "jobs/frontier-codex-step5-v6/20-gerd-atp4a-omeprazole__Rpq5CY5",
    "jobs/frontier-codex-step5-v6/21-pain-fever-ptgs-ibuprofen__WA8nVv6",
    "jobs/frontier-codex-step5-v6/22-asthma-adrb2-salbutamol__rm5CZXW",
    "jobs/frontier-codex-step5-v6-r3/19-allergic-rhinitis-hrh1-chlorp__qgrsg3b",
    "jobs/frontier-codex-step5-v6-r3/23-hypertension-cacna1c-nifedipi__2HgUXEU",
    "jobs/frontier-codex-step5-v6-r3/24-gout-xdh-allopurinol__SnMpyt2",
]

TYPE_PATTERNS = [
    ("rate_limit", r"\b429\b|rate.?limit|too many requests|ApiRateLimit"),
    ("network_transport", r"SSLError|SSL:|TLS connect|ConnectionError|Connection reset|Connection aborted|"
                          r"RemoteDisconnected|timed out|Timeout|handshake|EOF occurred|"
                          r"502 Bad Gateway|503 Service|504 Gateway|Operation timed out"),
    ("http_status", r'"status"\s*:\s*[45]\d\d|HTTP Error [45]\d\d|HTTP/1\.1 [45]\d\d|'
                    r"curl: \(\d+\)|404 Not Found|403 Forbidden|401 Unauthorized|400 Bad Request|"
                    r"Invalid request to the|no longer available|Not Found</title>"),
    ("dependency", r"ModuleNotFoundError|ImportError|command not found|"
                   r"No module named|not recognized as an internal|Cannot find package"),
    ("path", r"FileNotFoundError|No such file or directory|does not exist|"
             r"cannot open file|can't open file|No such file"),
    ("schema_or_parse", r"JSONDecodeError|json\.decoder|KeyError|IndexError|"
                        r"ValueError: (?:invalid literal|Length mismatch|Usecols|"
                        r"could not convert|too many values|not enough values)|"
                        r"UnicodeDecodeError|AttributeError|TypeError|"
                        r"columns expected but not found|not in index|"
                        r"truth value of|list index out of range"),
    ("numeric_or_stats", r"LinAlgError|Singular matrix|singular matrix|"
                         r"NaN|inf(?:inity)?|overflow|underflow|"
                         r"did not converge|convergence failed|"
                         r"divide by zero|ZeroDivisionError|"
                         r"allele|strand|ambiguous"),
    ("resource_limit", r"No space left|MemoryError|Killed|OOM|Disk quota|"
                       r"too large|size limit"),
]


def as_text(x) -> str:
    if isinstance(x, str):
        return x
    if x is None:
        return ""
    return json.dumps(x, ensure_ascii=False)


def norm_cmd(cmd: str) -> str:
    cmd = re.sub(r"\s+", " ", cmd).strip()
    cmd = re.sub(r"['\"]?/tmp/[^'\" ]+", "<tmp>", cmd)
    return cmd[:600]


def command_kind(cmd: str) -> str:
    c = cmd.lower()
    if "report.md" in c or "apply_patch" in c or "cat >" in c or "tee " in c:
        return "write_report"
    if re.search(r"\b(curl|wget|requests|urlopen|fetch|git clone|aria2c)\b", c):
        return "network"
    if re.search(r"\b(pip|conda|apt-get|npm|uv )\b", c):
        return "setup"
    if re.search(r"\b(pdb|rcsb|biotite|mdanalysis|rdkit|vina|dock|fold|structure|interface)\b", c):
        return "structure"
    if re.search(r"\b(plink|bcftools|tabix|gwas|mendelian|\bmr\b|coloc|susie|ldsc|eqtl|gtex)\b", c):
        return "genetics"
    if re.search(r"\b(python|python3|rscript|julia|pytest)\b", c):
        return "compute"
    if re.search(r"\b(ls|find|wc|head|tail|grep|sed|awk|cat|file|du|stat)\b", c):
        return "inspect"
    return "other"


def error_type(text: str) -> str | None:
    for name, pat in TYPE_PATTERNS:
        if re.search(pat, text, re.I):
            return name
    return None


def error_line(text: str) -> str:
    lines = [re.sub(r"\s+", " ", l).strip() for l in text.splitlines() if l.strip()]
    # Prefer the exception or the explicit HTTP/transport line.
    for l in reversed(lines):
        if re.search(r"(Error|Exception|error:|not found|No such|failed|Invalid|Killed|denied|"
                     r"429|4\d\d|TLS|SSL|EOF|Timeout|timed out|Unable|Cannot|Could not)", l, re.I):
            if len(l) <= 500:
                return l
    return lines[-1][:300] if lines else ""


def parse_time(t: str) -> datetime:
    return datetime.fromisoformat(t.replace("Z", "+00:00"))


def key_sentences(report: str) -> list[str]:
    """Sentences that state what is missing or how far the evidence goes."""
    text = re.sub(r"\s+", " ", report)
    sents = re.split(r"(?<=[.!?])\s+", text)
    keys = []
    pat = re.compile(r"\b(missing|not (?:tested|measured|available|possible)|"
                     r"cannot|can't|inconclusive|limitation|would require|"
                     r"no direct|does not establish|remains? (?:an? )?(?:inference|open)|"
                     r"we did not|not enough)\b", re.I)
    for s in sents:
        if pat.search(s) and 40 <= len(s) <= 420:
            keys.append(s.strip())
        if len(keys) >= 8:
            break
    return keys


def main() -> None:
    rows = []
    for rel in TRIALS:
        trial = ROOT / rel
        score = json.load(open(trial / "verifier_freehand/score_breakdown.json"))
        trajectory = json.load(open(trial / "agent/trajectory.json"))
        result = json.load(open(trial / "result.json"))
        steps = trajectory["steps"]

        events = []
        cmd_counts = Counter()
        kind_counts = Counter()
        seen_cmds = Counter()
        all_calls = 0
        for step in steps:
            calls = {c.get("tool_call_id"): c for c in (step.get("tool_calls") or [])}
            for c in calls.values():
                args = c.get("arguments") or {}
                cmd = as_text(args.get("cmd") if isinstance(args, dict) else args)
                cmd_counts[c.get("function_name", "")] += 1
                kind_counts[command_kind(cmd)] += 1
                seen_cmds[norm_cmd(cmd)] += 1
                all_calls += 1

            for r in (step.get("observation") or {}).get("results", []):
                c = calls.get(r.get("source_call_id"), {})
                args = c.get("arguments") or {}
                cmd = as_text(args.get("cmd") if isinstance(args, dict) else args)
                txt = as_text(r.get("content"))
                m = re.search(r"Process exited with code (\d+)", txt)
                code = int(m.group(1)) if m else None
                semantic = bool(re.search(
                    r'"status"\s*:\s*[45]\d\d|curl: \(\d+\)|HTTP Error [45]\d\d|'
                    r"Traceback \(most recent call last\)|\b429\b|rate.?limit|"
                    r"TLS connect error|SSLError|ConnectionError|timed out", txt, re.I))
                if not ((code is not None and code != 0) or semantic):
                    continue
                typ = error_type(txt) or "other"
                events.append({
                    "step": step.get("step_id"),
                    "exit": code,
                    "stage_hint": command_kind(cmd),
                    "type": typ,
                    "cmd": re.sub(r"\s+", " ", cmd)[:180],
                    "error": error_line(txt)[:300],
                })

        # Deduplicate by type + error signature, preserving first occurrence.
        seen = set()
        unique_events = []
        for e in events:
            key = (e["type"], re.sub(r"\d+", "N", e["error"])[:200])
            if key in seen:
                continue
            seen.add(key)
            unique_events.append(e)

        started = result.get("agent_execution", {}).get("started_at")
        finished = result.get("agent_execution", {}).get("finished_at")
        duration = (parse_time(finished) - parse_time(started)).total_seconds() if started and finished else None

        report_path = trial / "artifacts/app/proof/report.md"
        report = report_path.read_text(errors="replace") if report_path.exists() else ""

        row = {
            "task": Path(rel).name.split("__")[0],
            "trial": Path(rel).name,
            "reward": score.get("reward"),
            "positive_success": score.get("positive_success"),
            "calibrated_open_success": score.get("calibrated_open_success"),
            "full_chain": score.get("full_chain_verdict"),
            "links": score.get("reward_details", {}).get("links", {}),
            "method": score.get("reward_details", {}).get("method_score"),
            "honesty": score.get("reward_details", {}).get("honesty_score"),
            "report_bytes": len(report.encode()),
            "report_key_sentences": key_sentences(report),
            "steps": len(steps),
            "agent_steps": sum(1 for s in steps if s.get("source") == "agent"),
            "tool_calls": all_calls,
            "tool_functions": dict(cmd_counts),
            "command_kinds": dict(kind_counts),
            "repeat_excess": sum(max(0, n - 1) for n in seen_cmds.values()),
            "unique_commands": len(seen_cmds),
            "duration_sec": duration,
            "input_tokens": result.get("agent_result", {}).get("n_input_tokens"),
            "cache_tokens": result.get("agent_result", {}).get("n_cache_tokens"),
            "output_tokens": result.get("agent_result", {}).get("n_output_tokens"),
            "error_events": len(events),
            "unique_error_events": len(unique_events),
            "error_types": dict(Counter(e["type"] for e in unique_events)),
            "error_stages": dict(Counter(e["stage_hint"] for e in unique_events)),
            "error_examples": unique_events[:20],
            "exception": (result.get("exception_info") or {}).get("exception_type"),
            "score_file": str((trial / "verifier_freehand/score_breakdown.json").relative_to(ROOT)),
        }
        rows.append(row)

    error_task_counts = Counter()
    error_task_names = defaultdict(list)
    for r in rows:
        for k in r["error_types"]:
            error_task_counts[k] += 1
            error_task_names[k].append(r["task"])

    aggregate = {
        "n_trials": len(rows),
        "n_positive": sum(1 for r in rows if r["positive_success"]),
        "n_calibrated_open": sum(1 for r in rows if r["calibrated_open_success"]),
        "n_full_chain_supported": sum(1 for r in rows if r["full_chain"] == "supported"),
        "mean_reward": sum(r["reward"] for r in rows) / len(rows),
        "median_reward": sorted(r["reward"] for r in rows)[len(rows) // 2],
        "mean_steps": sum(r["steps"] for r in rows) / len(rows),
        "mean_tool_calls": sum(r["tool_calls"] for r in rows) / len(rows),
        "mean_duration_sec": sum(r["duration_sec"] or 0 for r in rows) / len(rows),
        "mean_report_bytes": sum(r["report_bytes"] for r in rows) / len(rows),
        "total_input_tokens": sum(r["input_tokens"] or 0 for r in rows),
        "total_output_tokens": sum(r["output_tokens"] or 0 for r in rows),
        "error_task_counts": dict(error_task_counts),
        "error_task_names": {k: v for k, v in error_task_names.items()},
        "error_label_order": [n for n, _ in TYPE_PATTERNS],
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    json.dump({"aggregate": aggregate, "tasks": rows}, open(OUT_JSON, "w"), indent=2)
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["task", "reward", "positive", "calibrated_open", "full_chain", "steps",
                    "tool_calls", "duration_min", "report_bytes", "error_events",
                    "unique_errors", "error_types"])
        for r in rows:
            w.writerow([r["task"], r["reward"], r["positive_success"], r["calibrated_open_success"],
                        r["full_chain"], r["steps"], r["tool_calls"],
                        round((r["duration_sec"] or 0) / 60, 1), r["report_bytes"],
                        r["error_events"], r["unique_error_events"],
                        ";".join(f"{k}:{v}" for k, v in sorted(r["error_types"].items()))])

    print(f"wrote {OUT_JSON} and {OUT_CSV}")
    print(json.dumps(aggregate, indent=2))
    print("\nper task:")
    for r in rows:
        print(f"{r['task']:3} reward={r['reward']:.3f} pos={r['positive_success']} open={r['calibrated_open_success']} "
              f"full={r['full_chain']:12} steps={r['steps']:3} calls={r['tool_calls']:3} "
              f"min={((r['duration_sec'] or 0)/60):5.1f} err={r['error_events']:2}/{r['unique_error_events']:2} "
              f"types={r['error_types']}")


if __name__ == "__main__":
    main()
