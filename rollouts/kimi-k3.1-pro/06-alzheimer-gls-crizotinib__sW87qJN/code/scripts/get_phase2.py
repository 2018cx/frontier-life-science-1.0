import requests
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/'
r=requests.get(u,timeout=90);print(r.status_code,len(r.content));print(r.text[:10000]);open('/app/data/GSE70138_index.html','w').write(r.text)
