from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

GT_PATH = Path(__file__).parent / "ground_truth.json"

OMICS_KINDS = {
    "raw_counts", "mutation", "copy_number", "single_cell", "raw_microarray",
    "crispr_screen", "proteomics", "metadata", "phenotype",
    "gwas_summary", "pqtl_summary", "perturbation_screen", "differential_expression",
}
MOLECULE_KINDS = {"protein_sequence", "protein_structure", "compound_structure", "complex_structure"}


def read_json(path: Path, default: Any = None) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return default


def gt() -> dict:
    return read_json(GT_PATH, {})


def claims(workspace: Path) -> dict:
    return read_json(workspace / "proof" / "claims.json", {})


def metrics(workspace: Path) -> dict:
    return read_json(workspace / "proof" / "metrics.json", {})


def manifest(workspace: Path) -> dict:
    return read_json(workspace / "data" / "raw" / "manifest.json", {})


def report(workspace: Path) -> str:
    try:
        return (workspace / "proof" / "report.md").read_text(encoding="utf-8")
    except OSError:
        return ""


def all_analysis_text(workspace: Path) -> str:
    chunks: list[str] = []
    for path in sorted((workspace / "analysis").rglob("*")):
        if path.is_file() and path.suffix.lower() in {".py", ".sh", ".txt", ".md", ".log"}:
            try:
                chunks.append(path.read_text(encoding="utf-8", errors="ignore"))
            except OSError:
                pass
    return "\n".join(chunks)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def finite_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def is_probability(value: Any) -> bool:
    return finite_number(value) and 0.0 <= float(value) <= 1.0


def raw_entries(workspace: Path) -> list[dict]:
    entries = manifest(workspace).get("files", [])
    return [x for x in entries if isinstance(x, dict)]


def raw_paths(workspace: Path) -> list[Path]:
    root = workspace / "data" / "raw"
    if not root.exists():
        return []
    return [p for p in root.rglob("*") if p.is_file() and p.name != "manifest.json" and p.stat().st_size > 0]


def manifest_integrity(workspace: Path) -> bool:
    entries = raw_entries(workspace)
    if not entries:
        return False
    for item in entries:
        rel = item.get("path")
        if not isinstance(rel, str) or not rel.startswith("data/raw/"):
            return False
        path = workspace / rel
        if not path.is_file():
            return False
        try:
            expected_bytes = int(item.get("bytes", -1))
        except (TypeError, ValueError):
            return False
        if expected_bytes != path.stat().st_size:
            return False
        digest = item.get("sha256", "")
        if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            return False
        if sha256(path) != digest:
            return False
        url = item.get("url", "")
        if not isinstance(url, str) or not url.startswith("https://"):
            return False
    return True


FORBIDDEN_RE = re.compile(
    r"opentargets|drugbank|dgidb|stitch|string-db|chembl|bindingdb|dsigdb|disgenet|ctdbase|"
    r"kegg|reactome|europepmc|clinicaltrials|openalex|semantic\s*scholar",
    re.IGNORECASE,
)


def forbidden_usage(workspace: Path) -> list[str]:
    hits: list[str] = []
    for item in raw_entries(workspace):
        url = str(item.get("url", ""))
        if FORBIDDEN_RE.search(url):
            hits.append(url)
    for path in sorted((workspace / "analysis").rglob("*")):
        if path.is_file() and path.suffix.lower() in {".py", ".sh", ".r", ".ipynb"}:
            try:
                text = path.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for match in FORBIDDEN_RE.finditer(text):
                hits.append(f"{path.relative_to(workspace)}:{match.group(0)}")
    return hits


def has_omics_dataset_count(workspace: Path, minimum: int = 2) -> bool:
    ids = {
        str(x.get("dataset_id"))
        for x in raw_entries(workspace)
        if x.get("data_kind") in OMICS_KINDS and x.get("dataset_id")
    }
    return len(ids) >= minimum


def has_molecule_kinds(workspace: Path, required: set[str]) -> bool:
    kinds = {str(x.get("data_kind")) for x in raw_entries(workspace)}
    return required.issubset(kinds)


def has_evidence_type(evidence: list[Any], allowed: set[str]) -> bool:
    return any(isinstance(x, dict) and x.get("type") in allowed for x in evidence)


def number_in_analysis(workspace: Path, value: Any, tolerance: float = 1e-6) -> bool:
    if not finite_number(value):
        return False
    target = float(value)
    pattern = re.compile(r"(?<![A-Za-z0-9_])[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")
    for path in sorted((workspace / "analysis" / "tables").glob("*.tsv")):
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        for token in pattern.findall(text):
            try:
                number = float(token)
            except ValueError:
                continue
            if abs(number - target) <= tolerance * max(1.0, abs(target)):
                return True
    return False


def concept_present(workspace: Path, alternatives: list[str]) -> bool:
    text = (report(workspace) + "\n" + all_analysis_text(workspace)).lower()
    return any(str(term).lower() in text for term in alternatives)


def resolved_ids(workspace: Path) -> dict:
    return claims(workspace).get("resolved_ids", {}) if isinstance(claims(workspace).get("resolved_ids", {}), dict) else {}


def evidence_list(workspace: Path) -> list[dict]:
    value = claims(workspace).get("evidence", [])
    return [x for x in value if isinstance(x, dict)] if isinstance(value, list) else []
