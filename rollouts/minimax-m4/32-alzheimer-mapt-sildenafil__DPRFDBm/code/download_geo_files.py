"""Download selected GEO supplementary files by sample-level URLs, with checksums."""
import sys, os, re, hashlib, concurrent.futures as cf
sys.path.insert(0,'/app/analysis')
from net import get

def parse_filelist(text):
    out=[]
    for line in text.splitlines():
        if line.startswith('File\t'):
            p=line.split('\t')
            out.append((p[1], int(p[3])))
    return out

def one(args):
    acc, name, size, outdir = args
    # GEO stores sample files under /geo/samples/GSMxxxnnn/GSMxxxxxxxx/suppl/
    m=re.match(r'(GSM\d+)_',name)
    if not m: return (name,'no gsm',0)
    gsm=m.group(1); prefix=gsm[:-3]+'nnn'
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{name}'
    path=os.path.join(outdir,name)
    if os.path.exists(path) and os.path.getsize(path)==size:
        return (name,'cached',size)
    for attempt in range(4):
        try:
            r=get(url,stream=True)
            if r.status_code!=200: return (name,f'http {r.status_code}',0)
            h=hashlib.sha256(); n=0
            with open(path+'.part','wb') as f:
                for chunk in r.iter_content(1024*1024):
                    if chunk: f.write(chunk); h.update(chunk); n+=len(chunk)
            os.replace(path+'.part',path)
            return (name,'ok',n)
        except Exception as e:
            err=repr(e)
    return (name,err,0)

def main(acc,outdir,pattern=None,workers=6):
    os.makedirs(outdir,exist_ok=True)
    base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/suppl/'
    r=get(base+'filelist.txt')
    files=parse_filelist(r.text)
    if pattern: files=[x for x in files if re.search(pattern,x[0])]
    print(acc,'files',len(files),'bytes',sum(x[1] for x in files),flush=True)
    with cf.ThreadPoolExecutor(workers) as ex:
        for res in ex.map(one,[(acc,n,s,outdir) for n,s in files]):
            print(*res,flush=True)

if __name__=='__main__':
    main(sys.argv[1],sys.argv[2],sys.argv[3] if len(sys.argv)>3 else None)
