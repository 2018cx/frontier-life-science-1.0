import sys; sys.path.insert(0,"scripts")
from httphelp import Robust
import json, time
H=Robust()
accs={"human":"P53396","rat":"P16638","mouse":"Q91V92","bovine":"Q32PF2","sheep":"Q2TCH3"}
allrows={}
for sp,acc in accs.items():
    Q={"query":{"type":"group","logical_operator":"and","nodes":[
     {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},
     {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name","operator":"exact_match","value":"UniProt"}}]},
     "return_type":"entry","request_options":{"paginate":{"start":0,"rows":200}}}
    d=H.post("https://search.rcsb.org/rcsbsearch/v2/query", json=Q).json()
    ids=[e["identifier"] for e in d.get("result_set",[])]
    print(sp,acc,"entries:",ids)
    for pid in ids:
        e=H.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}").json()
        method=e["exptl"][0]["method"]; res=e.get("rcsb_entry_info",{}).get("resolution_combined",[None])[0]
        ligs=[]
        for ne in e["rcsb_entry_container_identifiers"].get("non_polymer_entity_ids",[]) or []:
            n=H.get(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{ne}").json()
            ligs.append((n["pdbx_entity_nonpoly"]["comp_id"], n["pdbx_entity_nonpoly"]["name"]))
        allrows[f"{sp}:{pid}"]={"method":method,"res":res,"ligands":ligs}
        print("  ",pid,method,res,ligs)
json.dump(allrows, open("data/rcsb_acly_all_species_ligands.json","w"), indent=1)
bemp=[(k,v) for k,v in allrows.items() for c,n in v["ligands"] if "bemped" in (c+n).lower()]
print("\nBEMPEDO-RELATED:",bemp)
allc=sorted({c for v in allrows.values() for c,n in v["ligands"]})
print("all comp ids:",allc)
