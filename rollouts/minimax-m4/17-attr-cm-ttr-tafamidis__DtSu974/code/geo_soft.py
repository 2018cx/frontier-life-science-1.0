import sys,requests
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for acc in ['GSE294021','GSM8896735','GSM8896736','GSM8896741']:
 for u in [f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full',f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294021/soft/{acc}_family.soft.gz']:
  r=requests.get(u,timeout=120); print(acc,u,r.status_code,len(r.content),r.text[:300] if 'text' in r.headers.get('content-type','') else '')
  if r.status_code==200: open(f'/app/data/raw/geo/{acc}_{"soft.txt" if "acc.cgi" in u else "family.soft.gz"}','wb').write(r.content)
