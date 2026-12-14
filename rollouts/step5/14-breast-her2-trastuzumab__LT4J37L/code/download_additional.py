#!/usr/bin/env python3
"""Download independent DepMap replication and raw PRISM trastuzumab screens."""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import pathlib
import subprocess


ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

FILES = {
    "depmap/Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "depmap/CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "depmap/OmicsAbsoluteCNGene.csv": "https://ndownloader.figshare.com/files/51065303",
    "depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "depmap/AchillesCommonEssentialControls.csv": "https://ndownloader.figshare.com/files/51063560",
    "depmap/AchillesNonessentialControls.csv": "https://ndownloader.figshare.com/files/51063566",
    "prism/prism-repurposing-20q2-secondary-screen-mfi.csv": "https://ndownloader.figshare.com/files/36794562",
    "prism/prism-repurposing-20q2-secondary-screen-logfold-change.csv": "https://ndownloader.figshare.com/files/36794607",
    "prism/prism-repurposing-20q2-secondary-screen-replicate-collapsed-treatment-info.csv": "https://ndownloader.figshare.com/files/36794619",
    "prism/prism-repurposing-20q2-secondary-screen-cell-line-info.csv": "https://ndownloader.figshare.com/files/36794589",
    "prism/prism-repurposing-20q2-secondary-screen-readme.txt": "https://ndownloader.figshare.com/files/36794613",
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
    output = ROOT / "analysis" / "results" / "download_additional_manifest.json"
    output.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {output}", flush=True)


if __name__ == "__main__":
    main()
