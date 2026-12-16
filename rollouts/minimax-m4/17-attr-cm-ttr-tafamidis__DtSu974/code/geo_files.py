import sys,requests,re
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for gse in ['GSE294021','GSE153541','GSE175917','GSE67784']:
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:6]}nnn/{gse}/suppl/'
 r=requests.get(u,timeout=60); print('\n',gse,r.status_code,len(r.content)); print(r.text[:5000])
