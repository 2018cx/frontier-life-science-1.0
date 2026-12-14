import requests, pathlib, zipfile, io, time
BASE='https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEOD'
out=pathlib.Path('data'); out.mkdir(exist_ok=True)
def get(url, dest, timeout=180):
    dest=pathlib.Path(dest); dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists() and dest.stat().st_size>0: print('exists',dest); return dest
    for i in range(4):
        try:
            r=requests.get(url,timeout=timeout); r.raise_for_status(); dest.write_bytes(r.content)
            print('downloaded',dest,len(r.content)); return dest
        except Exception as e:
            print('retry',url,repr(e)); time.sleep(1+i)
    raise RuntimeError(url)
def unzip(dest, folder):
    with zipfile.ZipFile(dest) as z:
        z.extractall(folder)
    print('extracted',dest,'to',folder)

get(f'{BASE}/E-GEOD-1297/E-GEOD-1297.processed.1.zip',out/'E-GEOD-1297.processed.1.zip')
unzip(out/'E-GEOD-1297.processed.1.zip',out/'GSE1297')
get(f'{BASE}/E-GEOD-1297/E-GEOD-1297.sdrf.txt',out/'E-GEOD-1297.sdrf.txt')

for acc in ['E-GEOD-29652','E-GEOD-13214','E-GEOD-52022','E-GEOD-77320','E-GEOD-62663']:
    folder=out/acc.replace('E-GEOD-','GSE'); folder.mkdir(exist_ok=True)
    get(f'{BASE}/{acc}/{acc}.sdrf.txt',folder/f'{acc}.sdrf.txt')
    files=__import__('json').load(open(out/f'{acc}_files.json'))['items']
    for f in files:
        if f.get('Section')=='processed-data' and f.get('path','').endswith('sample_table.txt'):
            get(f'{BASE}/{acc}/{f["path"]}',folder/f['path'],timeout=90)
