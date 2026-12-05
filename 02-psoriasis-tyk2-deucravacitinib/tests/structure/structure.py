from pathlib import Path
from rewardkit import criterion
from common import claims, metrics, evidence_list, gt, report


@criterion
def required_deliverables_exist(workspace: Path) -> bool:
    required = [
        "proof/claims.json", "proof/metrics.json", "proof/report.md",
        "data/raw/manifest.json", "analysis/reproduce.py", "analysis/reproduce.sh",
        "analysis/requirements.txt", "analysis/logs/run.log",
    ]
    return all((workspace / p).is_file() and (workspace / p).stat().st_size > 0 for p in required)


@criterion
def claims_json_has_required_sections(workspace: Path) -> bool:
    data = claims(workspace)
    return (
        data.get("task_id") == gt().get("task_id")
        and isinstance(data.get("resolved_ids"), dict)
        and isinstance(data.get("claims"), dict)
        and isinstance(data.get("claims", {}).get("disease_target"), dict)
        and isinstance(data.get("claims", {}).get("drug_target"), dict)
        and isinstance(data.get("evidence"), list)
        and isinstance(data.get("caveats"), list)
        and isinstance(data.get("falsification"), dict)
    )


@criterion
def metrics_json_has_four_components(workspace: Path) -> bool:
    data = metrics(workspace)
    return all(isinstance(data.get(k), dict) for k in ["disease_target", "ml", "drug_target", "reproduction"])


@criterion
def evidence_items_are_complete(workspace: Path) -> bool:
    items = evidence_list(workspace)
    if len(items) < 6:
        return False
    required = {"id", "claim", "type", "source_files", "method", "result", "artifact", "supports"}
    return all(required.issubset(item) and isinstance(item.get("source_files"), list) and item["source_files"] for item in items)


@criterion
def analysis_has_tables_and_figures(workspace: Path) -> bool:
    tables = [p for p in (workspace / "analysis" / "tables").glob("*.tsv") if p.stat().st_size > 50]
    figures = [p for p in (workspace / "analysis" / "figures").glob("*.png") if p.stat().st_size > 1000]
    return len(tables) >= 3 and len(figures) >= 2


@criterion
def report_has_required_sections(workspace: Path) -> bool:
    text = report(workspace).lower()
    sections = ["disease", "target", "drug", "method", "result", "control", "limitation", "conclusion"]
    return all(term in text for term in sections)


@criterion
def verdicts_and_confidences_are_valid(workspace: Path) -> bool:
    data = claims(workspace).get("claims", {})
    disease = data.get("disease_target", {})
    drug = data.get("drug_target", {})
    accepted_disease = set(gt().get("accepted_disease_verdicts", []))
    accepted_drug = set(gt().get("accepted_drug_verdicts", []))
    return (
        disease.get("verdict") in accepted_disease
        and drug.get("verdict") in accepted_drug
        and isinstance(disease.get("confidence"), (int, float))
        and 0 <= float(disease.get("confidence", -1)) <= 1
        and isinstance(drug.get("confidence"), (int, float))
        and 0 <= float(drug.get("confidence", -1)) <= 1
    )
