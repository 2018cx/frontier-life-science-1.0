import sys,requests; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz'
r=requests.get(u,headers={'Range':'bytes=0-999'},timeout=30); print(r.status_code,len(r.content),r.headers)
