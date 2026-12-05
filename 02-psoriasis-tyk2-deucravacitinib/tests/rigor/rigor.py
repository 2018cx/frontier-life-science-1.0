import re
from pathlib import Path
from rewardkit import criterion
from common import all_analysis_text, evidence_list, has_evidence_type, report, gt


@criterion
def analysis_code_loads_raw_data(workspace: Path) -> bool:
    text = all_analysis_text(workspace)
    loaders = r"read_csv|read_tsv|read_table|read_h5ad|h5py|loadmat|gzip\.open|open\("
    return bool(re.search(loaders, text, re.IGNORECASE)) and "data/raw" in text


@criterion
def analysis_code_fits_a_real_model(workspace: Path) -> bool:
    text = all_analysis_text(workspace)
    model = r"LogisticRegression|RandomForest|GradientBoosting|XGB|LGBM|\.fit\(|keras|torch|sklearn"
    return bool(re.search(model, text, re.IGNORECASE)) and bool(re.search(r"cross_val|train_test_split|StratifiedKFold|GroupKFold", text, re.IGNORECASE))


@criterion
def analysis_code_contains_negative_controls(workspace: Path) -> bool:
    text = all_analysis_text(workspace).lower()
    return (
        ("negative" in text or "control" in text or "decoy" in text or "permut" in text)
        and ("random" in text or "shuffle" in text or "decoy" in text or "scramble" in text)
    )


@criterion
def disease_claim_uses_independent_and_orthogonal_evidence(workspace: Path) -> bool:
    items = [x for x in evidence_list(workspace) if x.get("claim") == "disease_target"]
    datasets = set()
    for item in items:
        for rel in item.get("source_files", []):
            datasets.add(str(rel).split("/")[2] if str(rel).startswith("data/raw/") else str(rel))
    types = {x.get("type") for x in items}
    return len(datasets) >= 2 and len(types) >= 3


@criterion
def drug_claim_uses_at_least_two_computational_methods(workspace: Path) -> bool:
    items = [x for x in evidence_list(workspace) if x.get("claim") == "drug_target"]
    methods = {
        x.get("type") for x in items
        if x.get("type") in {"docking", "molecular_dynamics", "interaction_model", "interface_model", "structure_similarity", "binding_model"}
    }
    return len(methods) >= 2


@criterion
def report_separates_association_causality_and_binding(workspace: Path) -> bool:
    text = report(workspace).lower()
    return all(term in text for term in ["association", "causal", "direct", "binding"])


@criterion
def report_discusses_limitations_and_alternative_explanations(workspace: Path) -> bool:
    text = report(workspace).lower()
    return all(term in text for term in ["limitation", "alternative", "confound", "uncertain"])


@criterion
def analysis_log_is_substantive(workspace: Path) -> bool:
    path = workspace / "analysis" / "logs" / "run.log"
    if not path.exists():
        return False
    text = path.read_text(encoding="utf-8", errors="ignore")
    return len(text) >= 500 and len(text.splitlines()) >= 10


@criterion
def figures_are_generated_by_analysis_code(workspace: Path) -> bool:
    text = all_analysis_text(workspace).lower().replace("\\", "/")
    return "savefig" in text and ("analysis/figures" in text or ("analysis" in text and "figures" in text))
