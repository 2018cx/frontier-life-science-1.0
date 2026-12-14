import requests,json,time
queries=['allergic rhinitis single-cell','allergic rhinitis scRNA','nasal mucosa single-cell','nasal epithelium single-cell','inferior turbinate single-cell','nasal allergic rhinitis','rhinitis transcriptomic']
out={}
for q in queries:
 r=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':q,'pageSize':1000},timeout=90)
 print('\nQUERY',q,'status',r.status_code)
 d=r.json(); out[q]=d
 print('hits',d.get('totalHits'))
 for h in d.get('hits',[]):
  if not h['accession'].startswith('S-EPMC'):
   print(h['accession'],h.get('type'),h.get('title'))
 time.sleep(1)
json.dump(out,open('/app/analysis/ebi_search_results.json','w'),indent=2)
