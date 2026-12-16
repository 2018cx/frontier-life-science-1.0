import sys,re,hashlib
sys.path.insert(0,'/app/analysis'); import net; net.install(); import requests
urls=[
 'https://rest.uniprot.org/uniprotkb/search?query=lanadelumab&format=json&size=10',
 'https://rest.uniprot.org/uniprotkb/search?query=%22DX-2930%22&format=json&size=10',
 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=protein&term=lanadelumab&retmode=json&retmax=20',
 'https://www.bing.com/search?q=site%3Aimgt.org%2FmAb-DB+lanadelumab',
 'https://duckduckgo.com/html/?q=site%3Aimgt.org%2FmAb-DB+lanadelumab',
 'https://html.duckduckgo.com/html/?q=lanadelumab+DX-2930+antibody+sequence'
]
for i,u in enumerate(urls):
 try:
  r=requests.get(u,headers={'User-Agent':'Mozilla/5.0'},timeout=60)
  print(i,r.status_code,len(r.content),r.url)
  open(f'/app/analysis/raw/search_{i}.txt','wb').write(r.content)
  open(f'/app/analysis/raw/search_{i}.url','w').write(r.url)
  if i<3: print(r.text[:800].replace('\n',' '))
  else:
   for m in re.findall(r'href=["\']([^"\']+)',r.text,re.I):
    if 'imgt' in m.lower() or 'lanadelumab' in m.lower(): print(' ',m[:300])
 except Exception as e: print(i,e)
