"""Walk a remote .tar file with HTTP range requests, list members, and download one member."""
import sys; sys.path.insert(0,'/app/analysis/code')
from fetch2 import get
import sys as _s

def _hdr(url, off, n=512):
    r = get(url, tries=6, timeout=60, headers={"User-Agent":"research","Range":f"bytes={off}-{off+n-1}"})
    if r.status_code != 206:
        raise RuntimeError(f"range failed {r.status_code} at {off}")
    return r.content

def list_members(url, max_members=2000, cache=None):
    members=[]
    off=0
    while len(members) < max_members:
        h = _hdr(url, off)
        if len(h) < 512: break
        if h[:512] == b"\x00"*512: break
        name = h[0:100].rstrip(b"\x00").decode(errors="ignore")
        size = int(h[124:136].rstrip(b"\x00 ").decode() or "0", 8)
        typ = h[156:157]
        members.append((off, name, size, typ))
        off += 512 + ((size + 511)//512)*512
    return members

def download_member(url, off, size, out):
    r = get(url, tries=6, timeout=600, headers={"User-Agent":"research","Range":f"bytes={off+512}-{off+512+size-1}"})
    open(out,"wb").write(r.content)
    return len(r.content)

if __name__=="__main__":
    url = _s.argv[1]
    ms = list_members(url)
    for off,name,size,typ in ms:
        if "Kidney" in name or "Heart" in name or "Muscle" in name or "Artery" in name or "Blood" in name:
            print(f"{off:12d} {size:12d} {name}")
    print("total members:", len(ms))
    print("first 5:", [m[1] for m in ms[:5]])
