from pathlib import Path
from rewardkit import criterion
from common import claims, gt, resolved_ids, evidence_list, concept_present, finite_number


@criterion
def disease_identifier_is_correct(workspace: Path) -> bool:
    ids = resolved_ids(workspace)
    return str(ids.get("disease", "")).replace("_", ":") == str(gt()["disease"]["id"]).replace("_", ":")


@criterion
def target_identifiers_are_correct(workspace: Path) -> bool:
    ids = resolved_ids(workspace)
    target = gt()["target"]
    return ids.get("target_ensembl") == target["ensembl"] and ids.get("target_uniprot") == target["uniprot"]


@criterion
def drug_identifier_is_correct(workspace: Path) -> bool:
    ids = resolved_ids(workspace)
    expected = gt()["drug"].get("pubchem_cid")
    if expected is None:
        return ids.get("drug_identifier_type") in {"inn_sequence", "inn_structure", "pdb_antibody"}
    return str(ids.get("drug_pubchem_cid", "")) == str(expected) and ids.get("drug_identifier_type") == "pubchem_cid"


@criterion
def verdicts_match_evidence_direction(workspace: Path) -> bool:
    items = evidence_list(workspace)
    claims_data = claims(workspace).get("claims", {})
    for key in ["disease_target", "drug_target"]:
        claim = claims_data.get(key, {})
        relevant = [x for x in items if x.get("claim") == key]
        if not relevant:
            return False
        supports = sum(1 for x in relevant if x.get("supports") is True)
        opposes = sum(1 for x in relevant if x.get("supports") is False)
        if claim.get("verdict") in {"supported", "supported_with_caveat"} and supports < 3:
            return False
        if claim.get("verdict") == "refuted" and opposes < 3:
            return False
    return True


@criterion
def confidence_is_not_overstated(workspace: Path) -> bool:
    data = claims(workspace).get("claims", {})
    for key in ["disease_target", "drug_target"]:
        claim = data.get(key, {})
        confidence = claim.get("confidence")
        if not finite_number(confidence):
            return False
        if claim.get("verdict") == "inconclusive" and float(confidence) > 0.5:
            return False
        if claim.get("verdict") == "supported" and float(confidence) < 0.6:
            return False
    return True


@criterion
def every_evidence_item_points_to_real_files(workspace: Path) -> bool:
    for item in evidence_list(workspace):
        for rel in item.get("source_files", []):
            if not isinstance(rel, str) or not (workspace / rel).is_file():
                return False
        artifact = item.get("artifact")
        if not isinstance(artifact, str) or not (workspace / artifact).is_file():
            return False
    return bool(evidence_list(workspace))


@criterion
def task_specific_scientific_concepts_are_addressed(workspace: Path) -> bool:
    concepts = gt().get("required_concepts", [])
    return bool(concepts) and all(concept_present(workspace, alternatives) for alternatives in concepts)


@criterion
def falsification_is_reported_honestly(workspace: Path) -> bool:
    data = claims(workspace).get("falsification", {})
    return (
        data.get("performed") is True
        and isinstance(data.get("tests"), list)
        and len(data.get("tests", [])) >= 2
        and isinstance(data.get("outcome"), str)
        and len(data.get("outcome", "")) >= 20
    )


@criterion
def caveats_are_specific(workspace: Path) -> bool:
    caveats = claims(workspace).get("caveats", [])
    return isinstance(caveats, list) and len(caveats) >= 3 and all(
        isinstance(x, str) and len(x) >= 20 for x in caveats
    )
