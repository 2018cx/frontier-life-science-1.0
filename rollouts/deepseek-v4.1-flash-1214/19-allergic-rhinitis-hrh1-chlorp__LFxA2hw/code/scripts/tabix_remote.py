#!/usr/bin/env python3
import sys, os, struct, gzip, zlib, time, json, argparse, bisect
sys.path.insert(0, os.path.dirname(__file__))
import dns_bootstrap; dns_bootstrap.install()
import requests

def parse_tbi(path):
    d=gzip.open(path,'rb').read(); off=4
    def take(fmt):
        nonlocal off
        x=struct.unpack_from(fmt,d,off); off+=struct.calcsize(fmt); return x[0] if len(x)==1 else x
    nref=take('<I'); fmt=take('<i'); cols=(take('<i'),take('<i'),take('<i')); meta=take('<i'); skip=take('<i'); lnm=take('<i'); names=d[off:off+lnm].split(b'\0')[:-1]; off+=lnm
    refs={}
    for ri in range(nref):
        nbin=take('<i'); bins={}
        for _ in range(nbin):
            bid=take('<I'); nc=take('<I'); chunks=struct.unpack_from('<'+'Q'*(2*nc),d,off); off+=16*nc; bins[bid]=chunks
        nintv=take('<i'); lin=struct.unpack_from('<'+'Q'*nintv,d,off); off+=8*nintv
        refs[names[ri].decode()]={'bins':bins,'lin':lin}
    return {'format':fmt,'cols':cols,'meta':meta,'skip':skip,'refs':refs}

def reg2bins(beg,end):
    end-=1; out=[0]
    out += list(range(1+(beg>>26),1+(end>>26)+1))
    out += list(range(9+(beg>>23),9+(end>>23)+1))
    out += list(range(73+(beg>>20),73+(end>>20)+1))
    out += list(range(585+(beg>>17),585+(end>>17)+1))
    out += list(range(4681+(beg>>14),4681+(end>>14)+1))
    return out

class RemoteBGZF:
    def __init__(self,url):
        self.url=url; self.cache={}
    def get(self,off,n):
        for a in range(10):
            try:
                r=requests.get(self.url,headers={'Range':f'bytes={off}-{off+n-1}'},timeout=(20,60))
                if r.status_code in (429,500,502,503,504): raise IOError('HTTP '+str(r.status_code))
                r.raise_for_status(); return r.content
            except Exception:
                if a==9: raise
                time.sleep(min(30,2**a))
    def block(self,off):
        if off in self.cache:return self.cache[off]
        raw=self.get(off,65536)
        if raw[:2]!=b'\x1f\x8b': raise ValueError(f'not BGZF at {off}: {raw[:4].hex()}')
        xlen=struct.unpack_from('<H',raw,10)[0]; extra=raw[12:12+xlen]; p=0; bsize=None
        while p+4<=len(extra):
            si=extra[p:p+2]; sl=struct.unpack_from('<H',extra,p+2)[0]; val=extra[p+4:p+4+sl]; p+=4+sl
            if si==b'BC' and sl==2: bsize=struct.unpack('<H',val)[0]+1
        if bsize is None: raise ValueError('no BC subfield')
        block=raw[:bsize]; data=zlib.decompress(block,31); self.cache[off]=(bsize,data); return bsize,data

def extract(url,tbi,chrom,beg,end):
    idx=parse_tbi(tbi); ref=idx['refs'][chrom]; chunks=[]
    for b in reg2bins(beg,end):
        if b in ref['bins']:
            c=ref['bins'][b]
            for i in range(0,len(c),2): chunks.append((c[i],c[i+1]))
    chunks=sorted(set(chunks)); bg=RemoteBGZF(url); out=[]
    for cs,ce in chunks:
        coff=cs>>16; uoff=cs&0xffff; endcoff=ce>>16; enduoff=ce&0xffff
        while True:
            bsize,data=bg.block(coff)
            stop=len(data) if (coff<endcoff or (coff==endcoff and enduoff==0)) else enduoff
            out.append(data[uoff:stop])
            if coff>=endcoff: break
            coff+=bsize; uoff=0
    text=b''.join(out).decode(errors='replace')
    return [l for l in text.splitlines() if l and not l.startswith('#')]

def lines_from_chunks(url,tbi,chrom,beg,end): return extract(url,tbi,chrom,beg,end)
if __name__=='__main__':
    url=sys.argv[1];tbi=sys.argv[2];chrom=sys.argv[3];beg=int(sys.argv[4]);end=int(sys.argv[5])
    ls=lines_from_chunks(url,tbi,chrom,beg,end);print('\n'.join(ls[:20]));print('n',len(ls),file=sys.stderr)
