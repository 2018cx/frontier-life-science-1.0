import concurrent.futures, hashlib, json, os, pathlib, time
import requests

records=json.load(open('/app/analysis/raw/pride_PXD005336_files_all.json'))
out=pathlib.Path('/app/analysis/raw/pride');out.mkdir(parents=True,exist_ok=True)
CHUNK=4*1024*1024

def get(url,start,end):
    last=None
    for attempt in range(12):
        try:
            r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(30,180),stream=True);r.raise_for_status()
            if r.status_code!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'):
                raise RuntimeError(f'bad range response {r.status_code} {r.headers.get("Content-Range")}')
            data=r.content
            if len(data)!=end-start+1:raise RuntimeError(f'short {len(data)}')
            return data
        except Exception as e:
            last=e;time.sleep(min(2**attempt,30))
    raise RuntimeError(f'{start}-{end}: {last!r}')

for name in ['Baricitinib_txt.zip','File_Mapping.xlsx']:
    rec=next(x for x in records if x.get('fileName')==name)
    loc=next(x['value'] for x in rec['publicFileLocations'] if x['value'].startswith('ftp://'))
    url=loc.replace('ftp://','https://');target=out/name;size=rec['fileSizeBytes']
    if target.exists() and target.stat().st_size==size:
        print(name,'already complete',flush=True);continue
    with target.open('wb') as h:h.truncate(size)
    ranges=[(s,min(s+CHUNK,size)-1) for s in range(0,size,CHUNK)]
    def transfer(bounds):
        s,e=bounds;data=get(url,s,e);fd=os.open(target,os.O_WRONLY)
        try:
            n=0
            while n<len(data):n+=os.pwrite(fd,data[n:],s+n)
        finally:os.close(fd)
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:list(ex.map(transfer,ranges))
    data=target.read_bytes();md5=hashlib.md5(data).hexdigest();sha=hashlib.sha256(data).hexdigest()
    result={'fileName':name,'url':url,'bytes':len(data),'md5':md5,'expected_md5':rec['checksum'],'md5_match':md5==rec['checksum'],'sha256':sha}
    (out/(name+'.checksum.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(name,result,flush=True)
    if md5!=rec['checksum']:raise RuntimeError(f'{name} checksum mismatch')
