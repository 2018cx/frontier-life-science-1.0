import sys,requests,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
u='https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz'
r=requests.get(u,timeout=600); print(r.status_code,len(r.content)); open('/app/data/raw/ensembl/Homo_sapiens.GRCh38.112.gtf.gz','wb').write(r.content)
