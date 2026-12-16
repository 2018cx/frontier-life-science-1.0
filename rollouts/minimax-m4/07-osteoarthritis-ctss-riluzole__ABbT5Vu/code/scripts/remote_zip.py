"""Seekable HTTP range reader for a remote ZIP archive."""
import io, requests, struct, zlib

class HTTPRangeFile(io.RawIOBase):
    def __init__(self, url, timeout=120):
        self.url=url; self.timeout=timeout; self.pos=0; self.session=requests.Session()
        r=self.session.head(url,allow_redirects=True,timeout=timeout)
        if r.status_code!=200: raise RuntimeError((r.status_code,r.text[:200]))
        self.size=int(r.headers['Content-Length']); self.url=r.url
        self.accept_ranges=r.headers.get('Accept-Ranges')
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, offset, whence=io.SEEK_SET):
        if whence==io.SEEK_SET: self.pos=offset
        elif whence==io.SEEK_CUR: self.pos+=offset
        elif whence==io.SEEK_END: self.pos=self.size+offset
        else: raise ValueError(whence)
        if self.pos<0: raise ValueError('negative seek')
        return self.pos
    def read(self, n=-1):
        if self.pos>=self.size: return b''
        if n<0 or self.pos+n>self.size: n=self.size-self.pos
        if n==0: return b''
        start=self.pos; end=start+n-1
        r=self.session.get(self.url,headers={'Range':f'bytes={start}-{end}'},timeout=self.timeout)
        if r.status_code not in (200,206): raise RuntimeError((r.status_code,r.text[:200]))
        data=r.content
        if r.status_code==200 and len(data)!=n: raise RuntimeError('server ignored range')
        self.pos+=len(data)
        return data
