import sys,requests,json,re
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for kw in ['transthyretin','ATTR','cardiac amyloidosis','amyloid cardiomyopathy']:
 u='https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword='+kw
 r=requests.get(u,timeout=180); print('\nKW',kw,r.status_code,len(r.content))
 try:d=r.json()
 except Exception as e: print(e); continue
 print('n',len(d))
 for x in d:
  txt=' '.join(str(x.get(k,'')) for k in ['accession','title','projectDescription','keywords','sampleAttributes','diseases'])
  if re.search(r'transthyretin|TTR|ATTR|amyloid|cardiomyopathy',txt,re.I):
   print(x.get('accession'),'|',x.get('title'),'|',x.get('publicationDate'),'|',x.get('organismsPart'),'|',x.get('diseases'))
