"""RCSB search for (a) entries whose full-text record mentions tafamidis and
(b) every entry with polymer entity UniProt P02766 (TTR); download coordinates
and entry metadata for all of them. Selection happens later, in 04_structure.py."""
import json
import os
import urllib.request

d = "/app/data/raw/pdb"

def search(query, fn):
    req = urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query",
                                 data=json.dumps(query).encode(),
                                 headers={"Content-Type": "application/json"})
    try:
        raw = urllib.request.urlopen(req, timeout=120).read()
    except Exception as e:
        print("search failed", e)
        return []
    if not raw:
        return []
    res = json.loads(raw)
    json.dump(res, open(f"{d}/{fn}", "w"), indent=1)
    print(fn, res["total_count"])
    return [r["identifier"] for r in res["result_set"]]

taf = search({"query": {"type": "terminal", "service": "full_text",
                        "parameters": {"value": "tafamidis"}},
              "return_type": "entry",
              "request_options": {"paginate": {"start": 0, "rows": 200}}}, "search_tafamidis_fulltext.json")
allttr = search({"query": {"type": "terminal", "service": "text",
                           "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                                          "operator": "exact_match", "value": "P02766"}},
                 "return_type": "entry",
                 "request_options": {"paginate": {"start": 0, "rows": 500}}}, "search_P02766_entries.json")
ids = sorted(set(taf) | set(allttr))
print("downloading", len(ids))
for pdb_id in ids:
    # coordinates for every entry; full metadata only for the tafamidis hits
    kinds = ("pdb", "cif", "json") if pdb_id in taf else ("pdb",)
    for kind in kinds:
        url = {"pdb": f"https://files.rcsb.org/download/{pdb_id}.pdb",
               "cif": f"https://files.rcsb.org/download/{pdb_id}.cif",
               "json": f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"}[kind]
        fn = f"{d}/{pdb_id}.{kind}"
        if os.path.exists(fn) and os.path.getsize(fn) > 0:
            continue
        try:
            open(fn, "wb").write(urllib.request.urlopen(url, timeout=120).read())
        except Exception as e:  # keep going; report at end
            print("FAILED", pdb_id, kind, e, flush=True)
print("done")
