import concurrent.futures, hashlib, json, os, pathlib, struct, time, zipfile
import requests

path=pathlib.Path('/app/analysis/raw/pride/Baricitinib_txt.zip')
records=json.load(open('/app/analysis/raw/pride_PXD005336_files_all.json'))
rec=next(x for x in records if x.get('fileName')=='Baricitinib_txt.zip')
loc=next(x['value'] for x in rec['publicFileLocations'] if x['value'].startswith('ftp://'))
url=loc.replace('ftp://','https://')
CHUNK=4*1024*1024

def get_range(start,end):
    last=None
    for attempt in range(15):
        try:
            r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(30,180),stream=True);r.raise_for_status()
            if r.status_code!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'):
                raise RuntimeError(f'bad range {r.status_code} {r.headers.get("Content-Range")}')
            data=r.content
            if len(data)!=end-start+1:raise RuntimeError(f'short {len(data)}')
            return data
        except Exception as e:
            last=e;time.sleep(min(2**attempt,30))
    raise RuntimeError(f'{start}-{end}: {last!r}')

with zipfile.ZipFile(path) as archive:
    targets=[]
    for info in archive.infolist():
        if not info.filename.endswith(('msmsScans.txt','msms.txt')):continue
        with path.open('rb') as handle:
            handle.seek(info.header_offset);header=handle.read(30)
        values=struct.unpack('<IHHHHHIIIHH',header)
        name_len,extra_len=values[-2:]
        data_offset=info.header_offset+30+name_len+extra_len
        end=data_offset+info.compress_size-1
        targets.append((info.filename,data_offset,end))
        print('repair target',info.filename,data_offset,end,'compressed bytes',info.compress_size,flush=True)

def transfer(bounds):
    start,end=bounds;data=get_range(start,end);fd=os.open(path,os.O_WRONLY)
    try:
        n=0
        while n<len(data):n+=os.pwrite(fd,data[n:],start+n)
    finally:os.close(fd)

jobs=[]
for _,start,end in targets:
    jobs.extend((s,min(s+CHUNK,end)) for s in range(start,end+1,CHUNK))
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as executor:
    list(executor.map(transfer,jobs))

with zipfile.ZipFile(path) as archive:
    bad=archive.testzip()
    print('ZIP testzip result:',bad,flush=True)
    for info in archive.infolist():
        if info.filename.endswith(('msmsScans.txt','msms.txt')):
            data=archive.read(info)
            print(info.filename,'bytes',len(data),'CRC OK',flush=True)
if bad is not None:raise RuntimeError(f'ZIP still corrupt: {bad}')
data=path.read_bytes();md5=hashlib.md5(data).hexdigest();sha=hashlib.sha256(data).hexdigest()
result={'fileName':path.name,'url':url,'bytes':len(data),'md5':md5,'expected_md5':rec['checksum'],'md5_match':md5==rec['checksum'],'sha256':sha,'zip_testzip':bad}
(path.with_suffix('.zip.checksum.json')).write_text(json.dumps(result,indent=2)+'\n')
print(result,flush=True)
if md5!=rec['checksum']:raise RuntimeError('MD5 still mismatched')
