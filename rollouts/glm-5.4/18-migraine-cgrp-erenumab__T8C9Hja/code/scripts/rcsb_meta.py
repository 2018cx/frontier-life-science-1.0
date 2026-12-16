import json,subprocess,os,sys
R="data.rcsb.org";IP=subprocess.check_output(["python3","/app/analysis/bin/resolve.py",R]).decode().strip()
ids=sys.argv[1].split()
q='{ entries(entry_ids:%s){ rcsb_id struct{title} rcsb_entry_info{resolution_combined} polymer_entities{ entity_poly{pdbx_seq_one_letter_code_can} rcsb_polymer_entity{pdbx_description} } nonpolymer_entities{ nonpolymer_comp{chem_comp{name}} } } }'%json.dumps(ids)
d=None
for i in range(8):
    r=subprocess.run(["curl","-s","-m","90","--noproxy","*","--resolve",f"{R}:443:{IP}","-H","Content-Type: application/json","-d",json.dumps({"query":q}),f"https://{R}/graphql"],capture_output=True,text=True)
    try:
        x=json.loads(r.stdout)
        if "data" in x: d=x;break
    except Exception: pass
json.dump(d,open("/app/data/raw/rcsb_cgrp_entries.json","w"))
for e in d["data"]["entries"]:
    pol="; ".join(f"{p['rcsb_polymer_entity']['pdbx_description']}[{len(p['entity_poly']['pdbx_seq_one_letter_code_can'])}]" for p in e["polymer_entities"])
    lig=",".join(p['nonpolymer_comp']['chem_comp']['name'][:22] for p in (e["nonpolymer_entities"] or []))
    print(e["rcsb_id"],e["rcsb_entry_info"]["resolution_combined"],"|",e["struct"]["title"][:95],"|",pol[:150],"|",lig)
