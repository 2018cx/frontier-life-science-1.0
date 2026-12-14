import json, subprocess
def post(payload):
    r=subprocess.run(['curl','-s','--http1.1','--retry','5','--retry-all-errors','--max-time','90','-X','POST',
        'https://search.rcsb.org/rcsbsearch/v2/query','-H','Content-Type: application/json','-d',json.dumps(payload)],
        capture_output=True,text=True)
    return json.loads(r.stdout)
def get(url):
    r=subprocess.run(['curl','-s','--http1.1','--retry','5','--retry-all-errors','--max-time','60',url],capture_output=True,text=True)
    return json.loads(r.stdout)
# A) all entries whose title mentions erenumab
q1={"query":{"type":"terminal","service":"text","parameters":{"attribute":"struct.title","operator":"contains_phrase","value":"erenumab"}},
    "request_options":{"return_all_hits":True},"return_type":"entry"}
ere=sorted(h['identifier'] for h in post(q1)['result_set'])
print('PDB entries with "erenumab" in title:',ere)
for e in ere:
    d=get(f'https://data.rcsb.org/rest/v1/core/entry/{e}')
    print(' ',e,'|',d['struct']['title'],'|',d['exptl'][0]['method'],d.get('rcsb_entry_info',{}).get('resolution_combined'),'A')
# B) all entries containing CALCRL (UniProt Q16602)
q2={"query":{"type":"terminal","service":"text","parameters":{
     "attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
     "operator":"exact_match","value":"Q16602"}},
    "request_options":{"return_all_hits":True},"return_type":"entry"}
calcrl=sorted(h['identifier'] for h in post(q2)['result_set'])
print('\nPDB entries containing CALCRL (Q16602):',len(calcrl)); print(calcrl)
inter=sorted(set(ere)&set(calcrl))
print('\nintersection (erenumab + CALCRL):',inter)
