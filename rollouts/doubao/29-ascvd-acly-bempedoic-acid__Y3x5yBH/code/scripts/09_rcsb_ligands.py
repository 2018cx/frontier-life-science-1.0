import requests, json, time
ids=json.load(open("data/rcsb_acly_entry_ids.json"))
S=requests.Session()
rows=[]
for pid in ids:
    e=S.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}",timeout=30).json()
    method=e["exptl"][0]["method"]; res=e.get("rcsb_entry_info",{}).get("resolution_combined",[None])[0]
    nonpoly=e["rcsb_entry_container_identifiers"].get("nonpolymer_entity_ids",[]) or []
    ligs=[]
    for eid in nonpoly:
        n=S.get(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}",timeout=30).json()
        c=n.get("rcsb_nonpolymer_entity_container_identifiers",{})
        comp=c.get("chem_comp_id")
        name=n.get("chem_comp",{}).get("name")
        formula=n.get("chem_comp",{}).get("formula")
        ligs.append((comp,name,formula))
    rows.append({"pdb":pid,"method":method,"res":res,"ligands":ligs})
    print(pid,method,res,ligs)
    time.sleep(0.15)
json.dump(rows, open("data/rcsb_acly_ligands.json","w"), indent=1)
# names containing bempedo or coa
allnames=sorted({(l[0],l[1]) for r in rows for l in r["ligands"]})
print("\nALL UNIQUE LIGANDS:")
for x in allnames: print(" ",x)
print("\nBEMP MATCHES:",[x for x in allnames if x[1] and ("bemped" in x[1].lower() or "bempedo" in x[1].lower())])
