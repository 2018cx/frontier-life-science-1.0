import sys,json,urllib.request,urllib.parse,time
sys.path.insert(0,'/app/analysis'); import netfetch
ids=json.load(open('/app/analysis/clinvar_esearch.json'))['esearchresult']['idlist']
out=[]
for i in range(0,len(ids),300):
 chunk=ids[i:i+300]
 data=urllib.parse.urlencode({'db':'clinvar','id':','.join(chunk),'retmode':'xml','rettype':'vcv'}).encode()
 req=urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',data=data,headers={'User-Agent':'evidence-rebuild/1.0'})
 with urllib.request.urlopen(req,timeout=120) as r: b=r.read()
 open(f'/app/analysis/clinvar_{i:04d}.xml','wb').write(b)
 print(i,len(b),flush=True)
 time.sleep(.4)
