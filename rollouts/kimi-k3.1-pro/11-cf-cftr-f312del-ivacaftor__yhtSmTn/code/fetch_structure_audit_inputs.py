"""Retrieve P13569-linked coordinates; no papers or conclusion sources are read."""
import concurrent.futures
import json
from pathlib import Path
import urllib.request
import time

ROOT = Path(__file__).resolve().parent / "data"
LOGGER = {"User-Agent": "CFTR-F312del-structure-audit/1.0"}
with (ROOT / "rcsb_search_human_cftr.json").open() as handle:
    query = json.load(handle)
ids = sorted({row["identifier"].partition("_")[0] for row in query["result_set"]})
(ROOT / "pdb_search_scope.json").write_text(json.dumps(ids, indent=2) + "\n")


def retrieve(pdb_id):
    path = ROOT / "rcsb" / f"{pdb_id}.cif"
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        return pdb_id, path.stat().st_size, "existing"
    for attempt in range(5):
        try:
            request = urllib.request.Request(
                f"https://files.rcsb.org/download/{pdb_id}.cif", headers=LOGGER
            )
            with urllib.request.urlopen(request, timeout=60) as response:
                payload = response.read()
            if not payload.endswith(b"\n") or b"_entry.id" not in payload:
                raise ValueError("incomplete/mmCIF response rejected")
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(payload)
            tmp.replace(path)
            return pdb_id, len(payload), "downloaded"
        except Exception as error:
            if attempt == 4:
                raise
            print(pdb_id, "retry", attempt + 1, repr(error), flush=True)
            time.sleep(2 ** attempt)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for pdb_id, size, status in pool.map(retrieve, ids):
            print(pdb_id, size, status, flush=True)
