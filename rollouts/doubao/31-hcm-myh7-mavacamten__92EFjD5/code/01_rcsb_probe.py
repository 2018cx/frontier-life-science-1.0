import json, requests, time

S = requests.Session(); S.headers.update({"User-Agent":"evidence-rebuild/1.0"})
entities = ["8QYQ_7","8QYR_2","9GZ1_7","9GZ2_5","9YP9_5","9YR7_4"]
out = {}
for e in entities:
    pdb_id, asym = e.split("_")
    ent = S.get(f"https://data.rcsb.org/rest/v1/core/non_polymer_entity/{pdb_id}/{asym}").json()
    time.sleep(0.3)
    entry = S.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}").json()
    time.sleep(0.3)
    out[e] = {"entity": ent, "entry": entry}
    cc = ent.get("rcsb_nonpolymer_entity_container_identifiers", {})
    print("="*90)
    print(e, "| chem_comp:", cc.get("chem_comp_id"), "| auth asym:", cc.get("auth_asym_ids"))
    print("title:", entry.get("struct",{}).get("title"))
    print("method:", entry.get("exptl",[{}])[0].get("method"),
          "| resolution:", entry.get("rcsb_entry_info",{}).get("resolution_combined"),
          "| year:", entry.get("rcsb_accession_info",{}).get("initial_release_date"))
json.dump(out, open("/app/data/rcsb/mavacamten_entities_raw.json","w"), indent=2)
print("\nsaved /app/data/rcsb/mavacamten_entities_raw.json")
