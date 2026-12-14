import json, urllib.request, urllib.error, time, concurrent.futures as cf

ENTRIES = "3LXN 3LXP 3NYX 3NZ0 3ZON 4GFO 4GIH 4GII 4GJ2 4GJ3 4GVJ 4OLI 4PO6 4PY1 4WOV 5C01 5C03 5F1Z 5F20 5TKD 5WAL 6AAM 6DBK 6DBM 6NSL 6NZE 6NZF 6NZH 6NZP 6NZQ 6NZR 6OVA 6VNS 6VNV 6VNX 6VNY 6X8F 6X8G 7AX4 7K7O 7K7Q 7UYR 7UYS 7UYT 7UYU 8EXN 8EYC 8S98 8S99 8S9A 8TB5 8TB6".split()
BASE = "https://data.rcsb.org/rest/v1/core"

def get(kind, key, tries=4):
    url = f"{BASE}/{kind}/{key}"
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=40) as r:
                return json.load(r)
        except Exception as ex:
            last = ex; time.sleep(1.5*(i+1))
    raise last

def entry_data(eid):
    out = {"entry": eid}
    try:
        e = get("entry", eid)
        out["method"] = e["exptl"][0]["method"]
        out["res"] = e.get("rcsb_entry_info",{}).get("resolution_combined")
        ids = e["rcsb_entry_container_identifiers"]
        out["nonpoly"] = ids.get("non_polymer_entity_ids", [])
        out["poly"] = ids.get("polymer_entity_ids", [])
        ligs = []
        for ne in out["nonpoly"]:
            ned = get("nonpolymer_entity", f"{eid}/{ne}")
            cid = ned["pdbx_entity_nonpoly"]["comp_id"]
            cc = get("chemcomp", cid)
            desc = cc.get("rcsb_chem_comp_descriptor", {}) or {}
            ligs.append({"comp": cid,
                         "name": cc.get("rcsb_chem_comp",{}).get("name"),
                         "formula": cc.get("rcsb_chem_comp",{}).get("formula"),
                         "smiles": desc.get("comp_smiles_standard") or desc.get("comp_smiles"),
                         "inchi": desc.get("comp_inchi")})
        out["ligands"] = ligs
        polyr = []
        for pe in out["poly"]:
            ped = get("polymer_entity", f"{eid}/{pe}")
            ids2 = ped.get("rcsb_polymer_entity_container_identifiers", {})
            polyr.append({"entity": pe, "uniprot_range": ids2.get("uniprot_pos"),
                          "desc": ped.get("rcsb_polymer_entity",{}).get("pdbx_description"),
                          "auth_asym": ids2.get("auth_asym_ids")})
        out["polymer"] = polyr
    except Exception as ex:
        out["error"] = repr(ex)
    return out

with cf.ThreadPoolExecutor(max_workers=3) as ex:
    results = list(ex.map(entry_data, ENTRIES))
with open("/app/analysis/work/rcsb_tyk2_entries.json","w") as f:
    json.dump(results, f, indent=1)
for r in results:
    if r.get("error"):
        print(r["entry"], "ERROR", r["error"]); continue
    lig = "; ".join(f'{l["comp"]}:{l["name"]}' for l in r["ligands"])
    pr = "; ".join(f'{p["desc"]} {p["uniprot_range"]}' for p in r["polymer"])
    print(r["entry"], r["method"], r["res"], "|", pr, "|", lig)
