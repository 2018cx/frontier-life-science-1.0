import json
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw"
OUT = ROOT / "analysis/tables"
results = {}
for label in ["graph_strict_smiles", "graph_relaxed_stereo_smiles", "graph_strict_inchi"]:
    record = json.loads((RAW / f"rcsb_CVL218_{label}.json").read_text())
    results[label] = {"total_count": record["total_count"], "entries": [x["identifier"] for x in record["result_set"]]}
intersection_response = RAW / "rcsb_CVL218_P09874_validated_intersection_response.json"
results["CVL218_and_P09874"] = {"http_status": 204, "n_response_bytes": intersection_response.stat().st_size, "entries": []}
block = gemmi.cif.read(str(RAW / "8TNB.cif")).sole_block()
results["8TNB"] = {
    "title": block.find_value("_struct.title"),
    "entity_descriptions": [row[0] for row in block.find("_entity.", ["pdbx_description"])],
    "interpretation_limit": "A designed binder is not human PARP1.",
}
block = gemmi.cif.read(str(RAW / "4R6E.cif")).sole_block()
results["4R6E"] = {
    "title": block.find_value("_struct.title"), "resolution_A": block.find_value("_reflns.d_resolution_high"),
    "protein_entity_descriptions": [row[0] for row in block.find("_entity.", ["pdbx_description"])],
}
print(json.dumps(results, indent=2))
(OUT / "structure_query_validated.json").write_text(json.dumps(results, indent=2))
