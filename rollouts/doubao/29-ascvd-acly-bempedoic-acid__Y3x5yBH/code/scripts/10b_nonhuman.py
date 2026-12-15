import sys; sys.path.insert(0,"scripts")
from httphelp import Robust
import json, time
H=Robust()
accs={"rat":"P16638","mouse":"Q91V92","bovine":"Q32PF2","sheep":"Q2TCH3"}
out={}
for sp,acc in accs.items():
    Q={"query":{"type":"group","logical_operator":"and","nodes":[
     {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},
     {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name","operator":"exact_match","value":"UniProt"}}]},
     "return_type":"entry","request_options":{"paginate":{"start":0,"rows":200}}}
    try:
        r=H.post("https://search.rcsb.org/rcsbsearch/v2/query", json=Q, tries=15)
        ids=[e["identifier"] for e in r.json().get("result_set",[])]
    except Exception as e:
        print(sp,"search failed",repr(e)[:100]); continue
    print(sp,acc,"entries:",ids)
    for pid in ids:
        try:
            e=H.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}",tries=15).json()
            method=e["exptl"][0]["method"]; res=e.get("rcsb_entry_info",{}).get("resolution_combined",[None])[0]
            ligs=[]
            for ne in e["rcsb_entry_container_identifiers"].get("non_polymer_entity_ids",[]) or []:
                n=H.get(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{ne}",tries=15).json()
                ligs.append((n["pdbx_entity_nonpoly"]["comp_id"], n["pdbx_entity_nonpoly"]["name"]))
            out[f"{sp}:{pid}"]={"method":method,"res":res,"ligands":ligs}
            print("  ",pid,method,res,ligs)
        except Exception as ex:
            print("  entry fail",pid,repr(ex)[:80])
json.dump(out, open("data/rcsb_acly_nonhuman_ligands.json","w"), indent=1)
bemp=[(k,v) for k,v in out.items() for c,n in v["ligands"] if "bemped" in (c+n).lower()]
print("BEMPEDO-RELATED:",bemp)
