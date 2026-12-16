import dns_patch, requests, re, sys, os
from concurrent.futures import ThreadPoolExecutor
acc=sys.argv[1]
text=open(f'/app/analysis/data/{acc}_family.soft').read()
urls=[]
for line in text.splitlines():
    if line.startswith('!Sample_supplementary_file') and ' = ' in line:
        u=line.split(' = ',1)[1].replace('ftp://','https://')
        if u!='NONE': urls.append(u)
print('files',len(urls))
def head(u):
    try:
        r=requests.head(u,allow_redirects=True,timeout=30)
        return u,r.status_code,r.headers.get('content-length'),r.url
    except Exception as e: return u,'ERR',repr(e),''
with ThreadPoolExecutor(max_workers=8) as ex:
    for x in ex.map(head,urls): print('\t'.join(map(str,x)))
