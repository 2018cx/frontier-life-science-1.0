import sys,requests,re
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
for kw in ['wtATTR','ATTRwt','wild-type ATTR','wild type transthyretin','transthyretin cardiac','TTR cardiac','TTR heart','amyloid heart']:
 r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects',params={'keyword':kw},timeout=180); print('\n',kw,r.status_code)
 try:d=r.json()
 except: print(r.text[:200]);continue
 print('n',len(d))
 for x in d:
  txt=' '.join(str(x.get(k,'')) for k in ['accession','title','projectDescription','sampleAttributes','diseases'])
  if re.search(r'transthyretin|TTR|ATTR|amyloid|cardi',txt,re.I): print(x.get('accession'),'|',x.get('title'),'|',x.get('publicationDate'),'|',x.get('organismsPart'),'|',x.get('diseases'))
