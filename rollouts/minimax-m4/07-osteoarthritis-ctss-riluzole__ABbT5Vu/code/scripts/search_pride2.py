import dns_patch,requests,json
for q in ['osteoarthritis cartilage','Proteolytic information flows human knee osteoarthritic cartilage','cathepsin S cartilage','OA cartilage synovial fluid degradomics']:
 r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects',params={'keyword':q,'pageSize':100,'page':0},timeout=60)
 print('\n',q,r.status_code,len(r.content))
 try:
  for p in r.json():
   print(p.get('accession'),p.get('title'),p.get('submissionDate'))
 except Exception as e: print(e,r.text[:200])
