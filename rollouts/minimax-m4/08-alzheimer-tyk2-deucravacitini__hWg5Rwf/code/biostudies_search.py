import sys,urllib.parse,json,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
q=' '.join(sys.argv[1:])
all=[]
for page in range(1,11):
 u='https://www.ebi.ac.uk/biostudies/api/v1/search?pageSize=100&page='+str(page)+'&query='+urllib.parse.quote(q)
 try:r=requests.get(u,timeout=60).json()
 except Exception as e: print('ERR',e);break
 hits=r.get('hits',[]);all+=hits
 if not hits:break
 time.sleep(.2)
print('total',len(all))
for h in all:
 a=h.get('accession','');t=h.get('title','')
 if a.startswith(('E-','GSE','ERP','PRJ','S-BSST','S-SCDT')) or any(x in t.lower() for x in ['transcriptom','rna-seq','expression','alzheimer']):
  print(a,'|',t,'|',h.get('type'),'|',h.get('release_date'),'| files',h.get('files'))
