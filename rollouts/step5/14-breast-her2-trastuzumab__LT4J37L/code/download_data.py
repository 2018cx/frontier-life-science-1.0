#!/usr/bin/env python3
"""Download versioned primary data used in the ERBB2/trastuzumab analysis."""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import pathlib
import subprocess


ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

FILES = {
    "sanger/model_list_20261013.csv": "https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv",
    "sanger/growth_rate_20220907.csv": "https://cog.sanger.ac.uk/cmp/download/growth_rate_20220907.csv",
    "sanger/gene_identifiers_20241212.csv": "https://cog.sanger.ac.uk/cmp/download/gene_identifiers_20241212.csv",
    "sanger/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip": "https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip",
    "sanger/CRISPR_KO_supplemental_information_20250624.csv": "https://cog.sanger.ac.uk/cmp/download/CRISPR_KO_supplemental_information_20250624.csv",
    "sanger/rnaseq_merged_20260323.zip": "https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip",
    "sanger/WGS_purple_CNV_genes_20260804.zip": "https://cog.sanger.ac.uk/cmp/download/WGS_purple_CNV_genes_20260804.zip",
    "sanger/Proteomics_20250211.zip": "https://cog.sanger.ac.uk/cmp/download/Proteomics_20250211.zip",
    "sanger/GDSC2_public_raw_data_27Oct23.zip": "https://cmp.cog.sanger.ac.uk/download/GDSC2_public_raw_data_27Oct23.zip",
    "sanger/GDSC2_fitted_dose_response_27Oct23.xlsx": "https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx",
    "sanger/screened_compounds_rel_8.5_inchi.csv": "https://cog.sanger.ac.uk/cmp/download/screened_compounds_rel_8.5_inchi.csv",
    "pdb/1N8Z.pdb": "https://files.rcsb.org/download/1N8Z.pdb",
    "pdb/3BE0.pdb": "https://files.rcsb.org/download/3BE0.pdb",
}


def sha256(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(item: tuple[str, str]) -> dict[str, object]:
    relative, url = item
    path = DATA / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    command = [
        "curl", "--fail", "--location", "--retry", "5", "--retry-all-errors",
        "--retry-delay", "2", "--connect-timeout", "30", "--max-time", "3600",
        "--output", str(path), url,
    ]
    print(f"Starting {relative}", flush=True)
    subprocess.run(command, check=True)
    result = {
        "path": str(path.relative_to(ROOT)),
        "url": url,
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
    }
    print(f"Finished {relative}: {result['bytes']} bytes", flush=True)
    return result


def main() -> None:
    records: list[dict[str, object]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(fetch, item) for item in FILES.items()]
        for future in concurrent.futures.as_completed(futures):
            records.append(future.result())
    manifest = sorted(records, key=lambda record: str(record["path"]))
    output = ROOT / "analysis" / "results" / "download_manifest.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {output}", flush=True)


if __name__ == "__main__":
    main()
