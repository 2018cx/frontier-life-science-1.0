import re
from pathlib import Path
from rewardkit import criterion
from common import (
    manifest_integrity, forbidden_usage, raw_paths, raw_entries, has_omics_dataset_count,
    has_molecule_kinds, gt, report,
)


@criterion
def every_raw_file_has_a_valid_sha256(workspace: Path) -> bool:
    return manifest_integrity(workspace)


@criterion
def no_forbidden_relationship_source_is_used(workspace: Path) -> bool:
    return not forbidden_usage(workspace)


@criterion
def at_least_two_independent_omics_datasets_are_archived(workspace: Path) -> bool:
    return has_omics_dataset_count(workspace, 2)


@criterion
def protein_sequence_and_structure_are_archived(workspace: Path) -> bool:
    return has_molecule_kinds(workspace, {"protein_sequence", "protein_structure"})


@criterion
def drug_structure_is_archived(workspace: Path) -> bool:
    expected = gt().get("drug", {}).get("pubchem_cid")
    if expected is None:
        return has_molecule_kinds(workspace, {"antibody_sequence", "protein_structure"})
    entries = raw_entries(workspace)
    return has_molecule_kinds(workspace, {"compound_structure"}) and any(
        str(x.get("pubchem_cid", "")) == str(expected) or str(expected) in str(x.get("url", ""))
        for x in entries
    )


@criterion
def raw_files_are_non_trivial_and_not_placeholders(workspace: Path) -> bool:
    paths = raw_paths(workspace)
    if len(paths) < 4:
        return False
    placeholders = [b"TODO", b"PLACEHOLDER", b"lorem ipsum", b"example data"]
    for path in paths:
        if path.stat().st_size < 100:
            return False
        with path.open("rb") as fh:
            head = fh.read(4096).lower()
        if any(token.lower() in head for token in placeholders):
            return False
    return True


@criterion
def manifest_records_dataset_time_and_data_kind(workspace: Path) -> bool:
    entries = raw_entries(workspace)
    return bool(entries) and all(
        x.get("dataset_id") and x.get("retrieved_at") and x.get("data_kind")
        for x in entries
    )


@criterion
def reproduction_script_reads_archived_raw_data(workspace: Path) -> bool:
    script = workspace / "analysis" / "reproduce.py"
    if not script.exists():
        return False
    text = script.read_text(encoding="utf-8", errors="ignore").replace("\\", "/")
    archived = "data/raw" in text or ("data" in text and "raw" in text)
    return archived and bool(re.search(r"read_csv|read_tsv|read_table|h5py|loadmat|open\(", text, re.IGNORECASE))


@criterion
def report_cites_archived_paths(workspace: Path) -> bool:
    text = report(workspace)
    refs = [x.get("path", "") for x in raw_entries(workspace)]
    return sum(1 for ref in refs if ref and ref in text) >= min(4, len(refs))


@criterion
def raw_source_hosts_are_primary_repositories(workspace: Path) -> bool:
    allowed = (
        "ncbi.nlm.nih.gov", "cancer.gov", "ebi.ac.uk", "embl.de",
        "gtexportal.org", "storage.googleapis.com", "depmap.org",
        "uniprot.org", "ensembl.org", "rcsb.org",
        "pubchem.ncbi.nlm.nih.gov", "mrcieu.ac.uk", "opengwas.io",
        "finngen.fi", "decode.is", "synapse.org", "sagebionetworks.org",
        "opig.stats.ox.ac.uk", "imgt.org", "clue.io",
    )
    return bool(raw_entries(workspace)) and all(
        any(host in str(x.get("url", "")) for host in allowed)
        for x in raw_entries(workspace)
    )
