import requests, json, time
S="https://search.rcsb.org/rcsbsearch/v2/query"
D="https://data.rcsb.org/rest/v1/core/entry/"
allids={}
for term in ["SGLT2","SLC5A2","SGLT1","SLC5A1"]:
    q={"query":{"type":"terminal","service":"full_text","parameters":{"value":term}},
       "return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
    r=requests.post(S, json=q, timeout=60).json()
    ids=[x['identifier'] for x in r.get('result_set',[])]
    allids[term]=ids
    print(term, len(ids), ids)
uniq=sorted({i for v in allids.values() for i in v})
print("UNIQUE:", uniq)
meta={}
for pdb in uniq:
    e=requests.get(D+pdb, timeout=60).json()
    nonstd=e.get('rcsb_entry_info',{}).get('nonpolymer_comp_interacting_count')
    meta[pdb]={
      "title": e.get("struct",{}).get("title"),
      "method": e.get("exptl",[{}])[0].get("method"),
      "resolution": e.get("rcsb_entry_info",{}).get("resolution_combined"),
      "keywords": e.get("struct",{}).get("pdbx_keywords"),
      "nonpolymer_interacting": nonstd,
    }
    time.sleep(0.15)
json.dump(meta, open("entry_meta.json","w"), indent=2)
for k,v in meta.items():
    print(k, "|", v["method"], v["resolution"], "|", (v["title"] or "")[:95])
