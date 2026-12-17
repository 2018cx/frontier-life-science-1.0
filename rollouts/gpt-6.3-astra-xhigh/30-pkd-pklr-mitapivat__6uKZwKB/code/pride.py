from fetch import *
import json, remotezip, requests, urllib3, gzip
j=json.load(open(get('PXD062723.json','https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD062723/files?pageSize=100')))
u=next(d['publicFileLocations'][0]['value'] for d in j if d['fileName']=='txt.zip').replace('ftp:','https:')
s=requests.Session();s.mount('https://',requests.adapters.HTTPAdapter(max_retries=urllib3.Retry(total=7,backoff_factor=.25)))
if not (raw/'peptides.txt.gz').exists():
    with remotezip.RemoteZip(u,session=s,timeout=50) as zipf:
        print(u,[(i.filename,i.compress_size) for i in zipf.infolist() if i.filename.endswith(('peptides.txt','proteinGroups.txt','summary.txt'))],flush=True)
        for n in ['summary.txt','peptides.txt']:
            i=next(i for i in zipf.infolist() if i.filename.split('/')[-1]==n)
            b=zipf.read(i); print(n,len(b),hex(i.CRC),sha256(b).hexdigest(),flush=True)
            with gzip.open(raw/(n+'.gz'),'wb') as f: f.write(b)
