import dns_patch,requests,json
for q in ['osteoarthritis cartilage','human osteoarthritis chondrocyte','cathepsin S osteoarthritis']:
 r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects',params={'keyword':q,'pageSize':100,'page':0},timeout=60)
 print('\n',q,r.status_code,len(r.content),r.url)
 try:
  j=r.json(); print('count',j.get('page',{}).get('totalElements'),j.keys())
  for p in j.get('_embedded',{}).get('projects',[]):
   print(p.get('accession'),p.get('title'),p.get('submissionDate'),p.get('organisms'))
 except Exception as e: print(r.text[:500],e)
