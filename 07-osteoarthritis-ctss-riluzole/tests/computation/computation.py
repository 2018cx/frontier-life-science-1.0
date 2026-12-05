import re
import subprocess
from pathlib import Path
from rewardkit import criterion
from common import metrics, number_in_analysis, finite_number, evidence_list, has_evidence_type


@criterion
def reproduction_script_runs_offline_and_succeeds(workspace: Path) -> bool:
    script = workspace / "analysis" / "reproduce.py"
    if not script.exists():
        return False
    try:
        text = script.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return False
    if re.search(r"requests\.(get|post)|urlopen|urllib\.request|curl\s|wget\s", text, re.IGNORECASE):
        return False
    try:
        proc = subprocess.run(
            ["bash", "analysis/reproduce.sh", "--check"],
            cwd=workspace,
            capture_output=True,
            text=True,
            timeout=300,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    output = workspace / "analysis" / "tables" / "reproduction_check.tsv"
    return proc.returncode == 0 and output.exists() and output.stat().st_size > 50


@criterion
def reproduction_outputs_key_metrics(workspace: Path) -> bool:
    data = metrics(workspace)
    values = []
    disease = data.get("disease_target", {})
    ml = data.get("ml", {})
    drug = data.get("drug_target", {})
    values.extend([disease.get("effect_size"), ml.get("score"), ml.get("baseline_score"), drug.get("score")])
    return all(number_in_analysis(workspace, value) for value in values)


@criterion
def disease_analysis_has_effect_size_and_multiple_testing(workspace: Path) -> bool:
    disease = metrics(workspace).get("disease_target", {})
    return (
        finite_number(disease.get("effect_size"))
        and finite_number(disease.get("p_value"))
        and 0 <= float(disease.get("p_value", -1)) <= 1
        and bool(disease.get("test"))
        and finite_number(disease.get("n_cases"))
        and float(disease.get("n_cases", 0)) > 0
        and finite_number(disease.get("n_controls"))
        and float(disease.get("n_controls", 0)) > 0
    )


@criterion
def ml_model_has_out_of_sample_evaluation(workspace: Path) -> bool:
    ml = metrics(workspace).get("ml", {})
    return (
        bool(ml.get("model"))
        and ml.get("evaluation") in {"cross_validation", "nested_cv", "holdout", "independent_cohort"}
        and finite_number(ml.get("score"))
        and finite_number(ml.get("baseline_score"))
        and 0 <= float(ml.get("score", -1)) <= 1
        and 0 <= float(ml.get("baseline_score", -1)) <= 1
    )


@criterion
def ml_has_permutation_and_negative_control(workspace: Path) -> bool:
    ml = metrics(workspace).get("ml", {})
    return (
        finite_number(ml.get("permutation_p"))
        and 0 <= float(ml.get("permutation_p", -1)) <= 1
        and finite_number(ml.get("target_importance"))
        and finite_number(ml.get("negative_control_importance"))
        and bool(ml.get("negative_control"))
    )


@criterion
def binding_analysis_has_negative_controls(workspace: Path) -> bool:
    drug = metrics(workspace).get("drug_target", {})
    controls = drug.get("negative_control_scores", [])
    return (
        drug.get("score_direction") in {"higher_is_better", "lower_is_better"}
        and finite_number(drug.get("score"))
        and isinstance(controls, list)
        and len(controls) >= 3
        and all(finite_number(x) for x in controls)
        and finite_number(drug.get("target_score_vs_control_p"))
    )


@criterion
def target_beats_declared_negative_controls(workspace: Path) -> bool:
    drug = metrics(workspace).get("drug_target", {})
    controls = [float(x) for x in drug.get("negative_control_scores", []) if finite_number(x)]
    if not finite_number(drug.get("score")) or len(controls) < 3:
        return False
    score = float(drug["score"])
    if drug.get("score_direction") == "higher_is_better":
        return score > sorted(controls)[len(controls) // 2]
    return score < sorted(controls)[len(controls) // 2]


@criterion
def key_metrics_are_traceable_to_result_tables(workspace: Path) -> bool:
    data = metrics(workspace)
    values = [
        data.get("disease_target", {}).get("effect_size"),
        data.get("ml", {}).get("score"),
        data.get("ml", {}).get("permutation_p"),
        data.get("drug_target", {}).get("score"),
    ]
    return all(number_in_analysis(workspace, value) for value in values)


@criterion
def computational_evidence_covers_both_claims(workspace: Path) -> bool:
    items = evidence_list(workspace)
    disease_types = {"differential_expression", "mutation", "copy_number", "single_cell", "ml_importance", "crispr_dependency"}
    binding_types = {"docking", "molecular_dynamics", "interaction_model", "interface_model", "structure_similarity", "binding_model"}
    return (
        has_evidence_type(items, disease_types)
        and has_evidence_type([x for x in items if x.get("claim") == "drug_target"], binding_types)
        and has_evidence_type(items, {"negative_control", "permutation", "falsification"})
    )
