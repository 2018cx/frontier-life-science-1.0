import sys,requests,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/uniprot',exist_ok=True)
for u,fn in [('https://rest.uniprot.org/uniprotkb/P02766.fasta','P02766.fasta'),('https://rest.uniprot.org/uniprotkb/P02766.json','P02766.json')]:
 r=requests.get(u,timeout=60); print(fn,r.status_code,len(r.content)); open('/app/data/raw/uniprot/'+fn,'wb').write(r.content)
