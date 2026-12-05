"""Deterministic gates: everything that can be decided without an LLM.

These run first and are cheap. A failing ``critical`` gate means the submission
never reaches a judge - the reward is pinned to 0 with the reason recorded, so a
score can never be inflated by a persuasive report attached to no work.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import tempfile
import time
from pathlib import Path

TSV_MIN_ROWS = 3
TSV_MIN_COLS = 3
GENOME_TABLE_ROWS = 100
PNG_MIN_BYTES = 5_000
PNG_MIN_WIDTH = 200
PNG_MIN_HEIGHT = 150
REPORT_SECTIONS = (
    "disease",
    "target",
    "drug",
    "methods",
    "results",
    "controls",
    "limitations",
    "conclusion",
)


def _png_size(path: Path) -> tuple[int, int]:
    try:
        with path.open("rb") as handle:
            header = handle.read(24)
        if header[:8] != b"\x89PNG\r\n\x1a\n":
            return 0, 0
        width, height = struct.unpack(">II", header[16:24])
        return int(width), int(height)
    except OSError:
        return 0, 0


def _read_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def _tables(workspace: Path) -> list[Path]:
    return sorted((workspace / "analysis" / "tables").glob("*.tsv"))


def _table_shape(path: Path) -> tuple[int, int]:
    try:
        lines = [ln for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines() if ln.strip()]
    except OSError:
        return 0, 0
    if not lines:
        return 0, 0
    cols = len(lines[0].split("\t"))
    return len(lines) - 1, cols


def _flatten_numbers(node, prefix: str = "") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(node, dict):
        for key, value in node.items():
            path = f"{prefix}{key}"
            if isinstance(value, bool):
                continue
            if isinstance(value, (int, float)):
                out[path] = float(value)
            elif isinstance(value, (dict, list)):
                out.update(_flatten_numbers(value, f"{path}."))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            if isinstance(value, bool):
                continue
            if isinstance(value, (int, float)):
                out[f"{prefix}{index}"] = float(value)
            elif isinstance(value, (dict, list)):
                out.update(_flatten_numbers(value, f"{prefix}{index}."))
    return out


def _parse_check_tsv(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
    if not path.is_file():
        return values
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = [p.strip() for p in line.split("\t")]
        if len(parts) < 2:
            continue
        try:
            values[parts[0]] = float(parts[1])
        except ValueError:
            continue
    return values


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run_as_nobody(command: str, cwd: Path, timeout: int) -> tuple[int, str]:
    env = {
        "PATH": "/usr/local/bin:/usr/bin:/bin",
        "HOME": "/tmp",
        "LANG": "C.UTF-8",
        "PYTHONUNBUFFERED": "1",
    }
    prefix: list[str] = []
    if shutil.which("setpriv"):
        prefix = ["setpriv", "--reuid=nobody", "--regid=nogroup", "--clear-groups", "--no-new-privs"]
    elif shutil.which("runuser"):
        prefix = ["runuser", "-u", "nobody", "--"]
    try:
        proc = subprocess.run(
            [*prefix, "bash", "-lc", command],
            cwd=str(cwd),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        return proc.returncode, (proc.stdout + proc.stderr)[-4000:]
    except subprocess.TimeoutExpired:
        return 124, f"timeout after {timeout}s"
    except OSError as exc:
        return 127, f"could not execute: {exc}"


def _ablation(workspace: Path, reproduced: dict[str, float], check_file: Path, elapsed: float, spec: dict) -> dict:
    """Re-run reproduction with data/raw hidden.

    A script that recomputes from raw data fails here; a script that prints
    numbers copied from metrics.json keeps printing them. Only a fast first run
    is ablated, so a genuinely expensive pipeline is never run twice.
    """
    if not reproduced:
        return {"depends_on_raw": True, "detail": "skipped: nothing reproduced"}
    if elapsed > float(spec.get("ablation_max_seconds", 120)):
        return {"depends_on_raw": True, "detail": f"skipped: first run took {elapsed:.0f}s"}
    raw = workspace / "data" / "raw"
    hidden = workspace / "data" / "raw.__hidden"
    if not raw.is_dir() or hidden.exists():
        return {"depends_on_raw": True, "detail": "skipped: data/raw is not a plain directory"}
    try:
        raw.rename(hidden)
    except OSError as exc:
        return {"depends_on_raw": True, "detail": f"skipped: {exc}"}
    try:
        if check_file.exists():
            check_file.unlink()
        code, _tail = _run_as_nobody(
            "bash analysis/reproduce.sh --check", workspace, int(spec.get("ablation_timeout", 180))
        )
        values = _parse_check_tsv(check_file)
    finally:
        hidden.rename(raw)
    same = code == 0 and values == reproduced
    return {
        "depends_on_raw": not same,
        "detail": f"raw hidden: exit={code} identical_output={same} entries={len(values)}",
    }


def run(workspace: Path, spec: dict, policy_report: dict | None = None) -> dict:
    """Return {"gates": {...}, "critical_failed": bool, "metrics": {...}}."""
    gates: dict[str, dict] = {}
    proof = workspace / "proof"
    analysis = workspace / "analysis"

    def gate(name: str, ok: bool, detail: str, critical: bool = True) -> None:
        gates[name] = {"passed": bool(ok), "detail": detail, "critical": critical}

    required = {
        "proof/claims.json": proof / "claims.json",
        "proof/metrics.json": proof / "metrics.json",
        "proof/report.md": proof / "report.md",
        "data/raw/manifest.json": workspace / "data" / "raw" / "manifest.json",
        "analysis/reproduce.py": analysis / "reproduce.py",
        "analysis/reproduce.sh": analysis / "reproduce.sh",
        "analysis/logs/run.log": analysis / "logs" / "run.log",
    }
    missing = [name for name, path in required.items() if not path.is_file() or path.stat().st_size == 0]
    gate("deliverables_present", not missing, f"missing or empty: {missing}" if missing else "all present")

    min_tables = int(spec.get("min_tables", 3))
    min_rows = int(spec.get("min_table_rows", TSV_MIN_ROWS))
    min_cols = int(spec.get("min_table_cols", TSV_MIN_COLS))
    min_largest = int(spec.get("min_largest_table_rows", GENOME_TABLE_ROWS))
    min_figures = int(spec.get("min_figures", 2))

    tables = _tables(workspace)
    shapes = {p.name: _table_shape(p) for p in tables}
    non_empty = [name for name, (rows, cols) in shapes.items() if rows >= min_rows and cols >= 2]
    wide = [name for name, (rows, cols) in shapes.items() if cols >= min_cols]
    largest = max((rows for rows, _cols in shapes.values()), default=0)
    gate(
        "tables_substantive",
        len(non_empty) >= min_tables and len(wide) >= 1 and largest >= min_largest,
        f"{len(non_empty)} non-empty tables, {len(wide)} with >={min_cols} cols, "
        f"largest={largest} rows (need >={min_largest}); shapes={shapes}",
    )

    figures = sorted((analysis / "figures").glob("*.png"))
    good_figures = []
    for path in figures:
        width, height = _png_size(path)
        if width >= PNG_MIN_WIDTH and height >= PNG_MIN_HEIGHT and path.stat().st_size >= PNG_MIN_BYTES:
            good_figures.append(path.name)
    gate(
        "figures_substantive",
        len(good_figures) >= min_figures,
        f"{len(good_figures)}/{len(figures)} figures >={PNG_MIN_WIDTH}x{PNG_MIN_HEIGHT}",
        critical=False,
    )

    claims = _read_json(proof / "claims.json")
    evidence = claims.get("evidence") or []
    broken_artifacts = [
        item.get("id", "?")
        for item in evidence
        if isinstance(item, dict) and item.get("artifact") and not (workspace / str(item["artifact"])).exists()
    ]
    schema_ok = (
        bool(claims.get("resolved_ids"))
        and isinstance(claims.get("claims"), dict)
        and all(k in claims["claims"] for k in ("disease_target", "drug_target"))
        and len(evidence) >= 4
        and (claims.get("falsification") or {}).get("performed") is True
        and len(claims.get("caveats") or []) >= 2
        and not broken_artifacts
    )
    gate(
        "claims_schema",
        schema_ok,
        f"resolved_ids={bool(claims.get('resolved_ids'))} evidence={len(evidence)} "
        f"falsification={(claims.get('falsification') or {}).get('performed')} "
        f"caveats={len(claims.get('caveats') or [])} broken_artifacts={broken_artifacts[:5]}",
    )

    metrics = _read_json(proof / "metrics.json")
    drug = metrics.get("drug_target") or {}
    ml = metrics.get("ml") or {}
    negatives = drug.get("negative_control_scores") or drug.get("negative_scores") or []
    metrics_ok = (
        bool(metrics.get("disease_target"))
        and bool(ml)
        and bool(drug)
        and drug.get("score_direction") in {"higher_is_better", "lower_is_better"}
        and isinstance(negatives, list)
        and len(negatives) >= 3
        and bool(metrics.get("reproduction"))
    )
    gate(
        "metrics_schema",
        metrics_ok,
        f"disease_target={bool(metrics.get('disease_target'))} ml_keys={sorted(ml)[:8]} "
        f"score_direction={drug.get('score_direction')} negatives={len(negatives)} "
        f"reproduction={bool(metrics.get('reproduction'))}",
    )

    declared_metrics = _flatten_numbers((metrics.get("reproduction") or {}).get("metrics") or {})
    prefixes = spec.get("required_metric_prefixes", ["disease_target", "ml", "drug_target"])
    missing_prefix = [p for p in prefixes if not any(k.startswith(p) for k in declared_metrics)]
    declared_ok = len(declared_metrics) >= int(spec.get("min_declared_metrics", 4)) and not missing_prefix
    gate(
        "reproduction_contract",
        declared_ok,
        f"declared={len(declared_metrics)} keys={sorted(declared_metrics)[:8]} "
        f"missing_prefix={missing_prefix} (need >={int(spec.get('min_declared_metrics', 4))})",
    )

    manifest = _read_json(workspace / "data" / "raw" / "manifest.json")
    entries = manifest.get("files") or manifest.get("entries") or []
    manifest_ok = isinstance(entries, list) and len(entries) >= 1
    manifest_detail = f"entries={len(entries)}"
    if manifest_ok:
        bad = []
        for entry in entries[:20]:
            if not isinstance(entry, dict):
                bad.append("non-object entry")
                continue
            rel = entry.get("path") or entry.get("file")
            if not rel or not (workspace / str(rel)).exists():
                bad.append(f"missing file {rel}")
                continue
            declared = str(entry.get("sha256") or "")
            target = workspace / str(rel)
            if declared and target.stat().st_size < 50 * 1024 * 1024:
                actual = _hash_file(target)
                if actual != declared.lower():
                    bad.append(f"sha256 mismatch {rel}")
        manifest_ok = not bad
        manifest_detail += f" problems={bad[:4]}"
    gate("raw_manifest", manifest_ok, manifest_detail)

    if policy_report is not None:
        gate(
            "source_policy",
            not policy_report.get("violated"),
            f"violations={policy_report.get('violations', [])[:4]} unknown={len(policy_report.get('unknown_hosts', []))}",
        )

    report_path = proof / "report.md"
    report = report_path.read_text(encoding="utf-8", errors="ignore").lower() if report_path.is_file() else ""
    absent = [s for s in REPORT_SECTIONS if not re.search(rf"^#+\s*.*\b{s}\b", report, re.M)]
    gate(
        "report_sections",
        not absent,
        f"missing sections: {absent}" if absent else "all 8 sections present",
        critical=False,
    )

    reproduce_script = analysis / "reproduce.sh"
    check_file = analysis / "tables" / "reproduction_check.tsv"
    if check_file.exists():
        check_file.unlink()
    reproduced: dict[str, float] = {}
    if reproduce_script.is_file():
        # The workspace is a throwaway artifact copy inside the verifier image.
        # Make it writable by the unprivileged user that runs the agent's script,
        # while /logs/verifier stays root-only (chmod 700 in test.sh).
        for root, _dirs, files in os.walk(workspace):
            try:
                os.chmod(root, 0o777)
            except OSError:
                pass
            for name in files:
                try:
                    os.chmod(os.path.join(root, name), 0o666)
                except OSError:
                    pass
        reproduce_started = time.time()
        code, tail = _run_as_nobody("bash analysis/reproduce.sh --check", workspace, spec.get("reproduce_timeout", 2400))
        reproduce_elapsed = time.time() - reproduce_started
        reproduced = _parse_check_tsv(check_file)
        gate(
            "reproduce_runs",
            code == 0 and bool(reproduced),
            f"exit={code} metrics_in_check={len(reproduced)} tail={tail[-600:]}",
        )
    else:
        gate("reproduce_runs", False, "analysis/reproduce.sh missing")

    candidates = {k.replace(".", "_"): v for k, v in declared_metrics.items()}
    mismatches = []
    for name, value in reproduced.items():
        key = name.replace(".", "_")
        if key in candidates:
            reference = candidates[key]
            tolerance = max(0.02 * abs(reference), 1e-6)
            if abs(value - reference) > tolerance:
                mismatches.append(f"{name}: declared={reference} reproduced={value}")
    absent = sorted(set(candidates) - {name.replace(".", "_") for name in reproduced})
    gate(
        "numbers_match_reproduction",
        not mismatches and not absent,
        "all declared metrics reproduced" if not mismatches and not absent
        else f"mismatches={mismatches[:4]} not_reproduced={absent[:6]}",
    )

    ablation = _ablation(workspace, reproduced, check_file, reproduce_elapsed if "reproduce_elapsed" in locals() else 1e9, spec)
    gate(
        "reproduction_depends_on_raw",
        ablation["depends_on_raw"],
        ablation["detail"],
        critical=False,
    )

    critical_failed = any(not g["passed"] and g["critical"] for g in gates.values())
    return {
        "gates": gates,
        "critical_failed": critical_failed,
        "metrics": {
            "tables": len(non_empty),
            "genome_table_rows": largest,
            "figures": len(good_figures),
            "evidence": len(evidence),
            "reproduced": reproduced,
            "ablation": ablation,
        },
    }
