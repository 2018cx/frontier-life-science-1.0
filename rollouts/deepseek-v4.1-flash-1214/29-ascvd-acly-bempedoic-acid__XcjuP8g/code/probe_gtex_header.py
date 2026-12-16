import sys,requests,zlib,io; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz'
r=requests.get(u,headers={'Range':'bytes=0-199999'},timeout=60); print(r.status_code,len(r.content))
d=zlib.decompressobj(16+zlib.MAX_WBITS); t=d.decompress(r.content)
print('decoded',len(t)); print(t[:2000].decode(errors='replace'))
open('/app/data/raw/gtex_artery_coronary_partial.tsv','wb').write(t)
