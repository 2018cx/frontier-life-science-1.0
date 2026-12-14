"""Minimal remote tabix (.tbi) reader over HTTP Range requests (bgzip)."""
import struct, gzip, io, zlib, urllib.request

def reg2bins(beg, end):
    bins=[0]
    for k in range(1+(beg>>26), 1+(end>>26)+1): bins.append(k)
    for k in range(9+(beg>>23), 9+(end>>23)+1): bins.append(k)
    for k in range(73+(beg>>20), 73+(end>>20)+1): bins.append(k)
    for k in range(585+(beg>>17), 585+(end>>17)+1): bins.append(k)
    for k in range(4681+(beg>>14), 4681+(end>>14)+1): bins.append(k)
    return bins

class RemoteTabix:
    def __init__(self, url, tbi_url=None):
        self.url=url
        self.tbi_url=tbi_url or url+".tbi"
        if self.tbi_url.startswith("http"):
            raw=urllib.request.urlopen(self.tbi_url).read()
        else:
            raw=open(self.tbi_url,"rb").read()
        if raw[:2]==b"\x1f\x8b":
            raw=gzip.decompress(raw)
        assert raw[:4]==b"TBI\x01"
        (self.n_ref,self.fmt,col_seq,col_beg,col_end,self.meta,self.skip,
         self.l_nm)=struct.unpack("<8i",raw[4:36])
        # tabix columns are 1-based; -1 for python
        self.c_seq=col_seq-1; self.c_beg=col_beg-1; self.c_end=col_end-1
        p=36
        self.names=[n.decode() for n in raw[p:p+self.l_nm].split(b"\x00") if n]
        p+=self.l_nm
        self.idx={}
        for ref in range(self.n_ref):
            (n_bin,)=struct.unpack("<i",raw[p:p+4]); p+=4
            chunks={}; lintv=[]
            for _ in range(n_bin):
                (bin_id,n_chk)=struct.unpack("<2i",raw[p:p+8]); p+=8
                ch=[]
                for _ in range(n_chk):
                    vb,ve=struct.unpack("<2Q",raw[p:p+16]); p+=16
                    ch.append((vb,ve))
                chunks[bin_id]=ch
            (n_intv,)=struct.unpack("<i",raw[p:p+4]); p+=4
            lintv=list(struct.unpack("<%dQ"%n_intv,raw[p:p+8*n_intv])); p+=8*n_intv
            self.idx[ref]=(chunks,lintv)

    def _fetch(self, start, end, tries=6):
        import time
        last=None
        for k in range(tries):
            try:
                req=urllib.request.Request(self.url, headers={"Range":f"bytes={start}-{end}"})
                return urllib.request.urlopen(req, timeout=120).read()
            except Exception as e:
                last=e; time.sleep(1.5*(k+1))
        raise last

    def fetch_lines(self, chrom, beg0, end0, nfields=None):
        ref=self.names.index(chrom)
        chunks,lintv=self.idx[ref]
        ioff=lintv[min(beg0>>14,len(lintv)-1)] if lintv else 0
        want=set(reg2bins(beg0,end0))
        selected=[]
        for b in want:
            for vb,ve in chunks.get(b,[]):
                if ve>=ioff: selected.append((vb,ve))
        selected.sort()
        out=[]
        for vb,ve in selected:
            cbeg=vb>>16; coff=vb&0xffff
            cend=ve>>16
            blob=self._fetch(cbeg,cend+65535)
            txt=b""; d=zlib.decompressobj(31); rest=blob
            while rest:
                txt+=d.decompress(rest)
                rest=d.unused_data
                if not rest: break
                d=zlib.decompressobj(31)
            lines=txt.split(b"\n")
            joined=b"\n".join(lines)
            if coff: joined=joined[coff:]
            out.append(joined)
        data=b"\n".join(out)
        seen=set()
        for line in data.split(b"\n"):
            if not line or line[0:1]==b"#": continue
            f=line.split(b"\t")
            try:
                pos0=int(f[self.c_beg])-1
            except Exception:
                continue
            if nfields is not None and len(f)!=nfields: continue
            if f[self.c_seq].decode()==chrom and pos0<end0 and int(f[self.c_end])>beg0 and line not in seen:
                seen.add(line)
                yield line.decode()
