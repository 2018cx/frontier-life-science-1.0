import json, urllib.request

def post(url, payload):
    req=urllib.request.Request(url, data=json.dumps(payload).encode(),
                               headers={'Content-Type':'application/json'})
    return json.load(urllib.request.urlopen(req, timeout=60))

def get(url):
    return json.load(urllib.request.urlopen(url, timeout=60))

def structures_for_uniprot(acc):
    q={"query":{"type":"terminal","service":"text","parameters":{
        "attribute":"rcsb_polymer_entity_container_identifiers.uniprot_ids","operator":"in","value":acc}},
       "return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
    r=post("https://search.rcsb.org/rcsbsearch/v2/query", q)
    return [x['identifier'] for x in r.get('result_set',[])]

for acc,name in [('P07550','ADRB2'),('P08588','ADRB1')]:
    ids=structures_for_uniprot(acc)
    print(f'== {name} ({acc}): {len(ids)} PDB entries ==')
    rows=[]
    for pid in ids:
        try:
            e=get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}')
            res=e['rcsb_entry_info']['resolution_combined'][0]
            nps=e['rcsb_entry_info'].get('deposited_nonpolymer_entity_instance_count',0)
            # ligands
            ne=get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}')
            rows.append((pid,res,nps))
        except Exception as ex:
            rows.append((pid,None,str(ex)[:30]))
    for pid,res,nps in sorted(rows,key=lambda x:(x[1] is None,x[1] or 99)):
        print(f'  {pid}  resolution={res}  nonpolymer_entities={nps}')
