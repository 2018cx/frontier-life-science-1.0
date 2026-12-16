"""List a remote zip's central directory using HTTP range requests (no full download)."""
import sys, io, zipfile, subprocess, json

class HttpFile(io.RawIOBase):
    def __init__(self, url, chunk=4<<20):
        self.url=url; self.pos=0; self.chunk=chunk
        h=subprocess.run(["curl","-sIL","--max-time","60",url],capture_output=True,text=True).stdout
        self.size=int([l for l in h.splitlines() if l.lower().startswith("content-length")][-1].split(":")[1])
    def seekable(self): return True
    def readable(self): return True
    def seek(self,off,whence=0):
        if whence==0: self.pos=off
        elif whence==1: self.pos+=off
        else: self.pos=self.size+off
        return self.pos
    def tell(self): return self.pos
    def read(self,n=-1):
        if n is None or n<0: n=self.size-self.pos
        if n==0: return b""
        n=min(n,self.size-self.pos)
        end=self.pos+max(n,self.chunk)-1; end=min(end,self.size-1)
        r=subprocess.run(["curl","-sL","--max-time","300","-r",f"{self.pos}-{end}",self.url],capture_output=True)
        data=r.stdout[:n]; self.pos+=len(data); return data

if __name__=="__main__":
    url=sys.argv[1]; out=sys.argv[2]
    f=HttpFile(url)
    z=zipfile.ZipFile(f)
    names=[(i.filename,i.file_size,i.compress_size) for i in z.infolist()]
    json.dump(names,open(out,"w"))
    print("entries",len(names))
    for n in names[:40]: print(n)
