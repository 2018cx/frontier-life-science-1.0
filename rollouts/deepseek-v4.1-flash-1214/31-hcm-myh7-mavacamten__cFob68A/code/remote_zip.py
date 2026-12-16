import io, struct, zlib, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, '/app/analysis')
import net

class RemoteZip:
    def __init__(self, url):
        self.url=url; self.entries={}
        r=net.get(url,headers={'Range':'bytes=-131072'}); r.raise_for_status()
        cr=r.headers.get('content-range'); self.size=int(cr.rsplit('/',1)[1])
        tail=r.content; base=self.size-len(tail)
        i=tail.rfind(b'PK\x05\x06')
        if i<0: raise ValueError('No EOCD')
        _,_,_,_,_,cdsize,cdoff,_=struct.unpack_from('<IHHHHIIH',tail,i)
        loc=tail.rfind(b'PK\x06\x07',0,i)
        if loc>=0:
            _,_,z64off,_=struct.unpack_from('<IIQI',tail,loc)
            rr=net.get(url,headers={'Range':f'bytes={z64off}-{z64off+55}'});rr.raise_for_status()
            z=rr.content
            if z[:4]!=b'PK\x06\x06': raise ValueError('bad zip64')
            cd_rec_size,cd_offset=struct.unpack_from('<QQ',z,40)
            cdsize=cd_rec_size
        else: cd_offset=cdoff
        rr=net.get(url,headers={'Range':f'bytes={cd_offset}-{cd_offset+cdsize-1}'}); rr.raise_for_status()
        cd=rr.content; pos=0
        while pos+46<=len(cd):
            if cd[pos:pos+4]!=b'PK\x01\x02': raise ValueError(('bad central',pos))
            vals=struct.unpack_from('<6H3I5H2I',cd,pos+4)
            made,need,flags,comp,mtime,mdate,crc,csz,usz,nlen,elen,clen,disk,iattr,eattr,off=vals
            name=cd[pos+46:pos+46+nlen].decode('utf-8',errors='replace')
            extra=cd[pos+46+nlen:pos+46+nlen+elen]
            # ZIP64 extra values, in documented order for fields set to FFFFFFFF
            if 0xffffffff in (csz,usz,off):
                p=0
                while p+4<=len(extra):
                    eid,eln=struct.unpack_from('<HH',extra,p); data=extra[p+4:p+4+eln];p+=4+eln
                    if eid==1:
                        q=0
                        if usz==0xffffffff: usz=struct.unpack_from('<Q',data,q)[0];q+=8
                        if csz==0xffffffff: csz=struct.unpack_from('<Q',data,q)[0];q+=8
                        if off==0xffffffff: off=struct.unpack_from('<Q',data,q)[0];q+=8
            self.entries[name]={'comp':comp,'csize':csz,'usize':usz,'crc':crc,'off':off,'flags':flags}
            pos += 46+nlen+elen+clen
    def read(self,name):
        e=self.entries[name]; rr=net.get(self.url,headers={'Range':f"bytes={e['off']}-{e['off']+29}"});rr.raise_for_status(); lh=rr.content
        if lh[:4]!=b'PK\x03\x04': raise ValueError('bad local')
        nlen,elen=struct.unpack_from('<HH',lh,26)
        start=e['off']+30+nlen+elen
        rr=net.get(self.url,headers={'Range':f"bytes={start}-{start+e['csize']-1}"});rr.raise_for_status(); raw=rr.content
        if e['comp']==0: out=raw
        elif e['comp']==8: out=zlib.decompress(raw,-15)
        else: raise ValueError(('compression',e['comp']))
        if len(out)!=e['usize'] or (zlib.crc32(out)&0xffffffff)!=e['crc']: raise ValueError('crc/size')
        return out

    def read_parallel(self, name, workers=64, chunk_size=500_000):
        """Fetch one compressed member with parallel byte ranges and inflate it."""
        e=self.entries[name]
        r=net.get(self.url,headers={'Range':f"bytes={e['off']}-{e['off']+29}"},timeout=90)
        r.raise_for_status(); lh=r.content
        if lh[:4]!=b'PK\x03\x04': raise ValueError('bad local')
        nlen,elen=struct.unpack_from('<HH',lh,26)
        start=e['off']+30+nlen+elen
        ranges=[]
        for p in range(0,e['csize'],chunk_size):
            ranges.append((len(ranges),start+p,min(chunk_size,e['csize']-p)))
        def fetch(item):
            idx,a,n=item
            last=None
            for attempt in range(8):
                try:
                    rr=net.get(self.url,headers={'Range':f'bytes={a}-{a+n-1}'},timeout=180)
                    rr.raise_for_status()
                    if len(rr.content)!=n: raise ValueError((len(rr.content),n))
                    return idx,rr.content
                except Exception as exc:
                    last=exc;time.sleep(min(2**attempt,10))
            raise last
        parts=[None]*len(ranges)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs=[pool.submit(fetch,x) for x in ranges]
            for j,f in enumerate(as_completed(futs),1):
                i,b=f.result();parts[i]=b
                if j%50==0: print('ranged',j,'/',len(ranges),flush=True)
        raw=b''.join(parts)
        if e['comp']==0: out=raw
        elif e['comp']==8: out=zlib.decompress(raw,-15)
        else: raise ValueError(('compression',e['comp']))
        if len(out)!=e['usize'] or (zlib.crc32(out)&0xffffffff)!=e['crc']:
            raise ValueError('crc/size')
        return out

if __name__=='__main__':
    z=RemoteZip(sys.argv[1]);
    pat=sys.argv[2].lower() if len(sys.argv)>2 else ''
    for n,e in z.entries.items():
        if pat in n.lower(): print(e['usize'],e['csize'],n)
