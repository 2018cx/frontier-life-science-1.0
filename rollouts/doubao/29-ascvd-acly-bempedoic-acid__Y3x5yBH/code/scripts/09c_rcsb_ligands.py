import requests, json, time
ids=json.load(open("data/rcsb_acly_entry_ids.json"))
S=requests.Session()
rows=[]
for pid in ids:
    e=S.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}",timeout=30).json()
    method=e["exptl"][0]["method"]; res=e.get("rcsb_entry_info",{}).get("resolution_combined",[None])[0]
    nonpoly=e["rcsb_entry_container_identifiers"].get("non_polymer_entity_ids",[]) or []
    ligs=[]
    for eid in nonpoly:
        n=S.get(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}",timeout=30).json()
        comp=n["pdbx_entity_nonpoly"]["comp_id"]; name=n["pdbx_entity_nonpoly"]["name"]
        nmol=n.get("rcsb_nonpolymer_entity",{}).get("pdbx_number_of_molecules")
        ligs.append((comp,name,nmol))
    rows.append({"pdb":pid,"method":method,"res":res,"ligands":ligs})
    print(pid,method,res,ligs)
    time.sleep(0.05)
json.dump(rows, open("data/rcsb_acly_ligands.json","w"), indent=1)
uniq={}
for r in rows:
    for comp,name,nmol in r["ligands"]: uniq[comp]=name
print("\nUNIQUE LIGANDS ("+str(len(uniq))+"):")
for k,v in sorted(uniq.items()): print(" ",k,"=",v)
print("\nBEMP MATCHES:",[(k,v) for k,v in uniq.items() if "bemped" in (v+k).lower()])
