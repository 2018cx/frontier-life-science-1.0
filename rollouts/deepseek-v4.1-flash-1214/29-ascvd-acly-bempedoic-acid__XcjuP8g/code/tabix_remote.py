#!/usr/bin/env python3
"""Minimal HTTP-range Tabix (TBI v1) reader for BGZF text files."""
import gzip, struct, sys, time, zlib, requests
sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()

def _i32(d,o): return struct.unpack_from('<i',d,o)[0]
def _u32(d,o): return struct.unpack_from('<I',d,o)[0]
def _u64(d,o): return struct.unpack_from('<Q',d,o)[0]

class TabixIndex:
    def __init__(self, data, verbose=False):
        d = gzip.decompress(data) if data[:2]==b'\x1f\x8b' else data
        assert d[:4]==b'TBI\x01', d[:4]
        hdr=struct.unpack_from('<8i',d,4)
        self.n_ref,self.fmt,self.col_seq,self.col_beg,self.col_end,self.meta,self.skip,self.l_nm=hdr
        self.col_seq-=1; self.col_beg-=1; self.col_end-=1
        o=36
        self.names=[x.decode() for x in d[o:o+self.l_nm].split(b'\0') if x]
        self.names += [f'seq{i}' for i in range(len(self.names),self.n_ref)]
        o+=self.l_nm
        if verbose: print('n_ref',self.n_ref,'fmt',self.fmt,'cols',self.col_seq,self.col_beg,self.col_end,'meta',self.meta,'skip',self.skip,'l_nm',self.l_nm,'names',len(self.names),file=sys.stderr)
        self.bins={}; self.linear={}
        for ri in range(self.n_ref):
            nb=_i32(d,o); o+=4; bd={}
            for j in range(nb):
                bin_=_u32(d,o); o+=4; nc=_i32(d,o); o+=4; chunks=[]
                for k in range(nc):
                    cb=_u64(d,o); ce=_u64(d,o); o+=16; chunks.append((cb,ce))
                bd[bin_]=chunks
            self.bins[ri]=bd
            ni=_i32(d,o); o+=4; li=[]
            for j in range(ni): li.append(_u64(d,o)); o+=8
            self.linear[ri]=li
    def chr_ix(self, chrom):
        chrom=str(chrom).replace('chr','')
        for i,n in enumerate(self.names):
            if n.replace('chr','')==chrom: return i
        if chrom=='23': return self.chr_ix('X')
        if chrom=='24': return self.chr_ix('Y')
        raise KeyError(chrom)
    @staticmethod
    def reg2bins(beg,end):
        # Tabix uses 0-based half-open coordinates internally.
        if beg<1: beg=1
        if end<beg: end=beg
        beg-=1  # convert 1-based inclusive input to 0-based start
        end-=1
        bins={0}
        for k in range(beg>>26, (end>>26)+1): bins.add(1+k)
        for k in range((beg>>23)&7, ((end>>23)&7)+1): bins.add(9+k)
        for k in range((beg>>20)&63, ((end>>20)&63)+1): bins.add(73+k)
        for k in range((beg>>17)&511, ((end>>17)&511)+1): bins.add(585+k)
        for k in range((beg>>14)&8191, ((end>>14)&8191)+1): bins.add(4681+k)
        return sorted(bins)
    def chunks(self, chrom, start, end):
        ri=self.chr_ix(chrom); chunks=[]
        for b in self.reg2bins(start,end): chunks += self.bins[ri].get(b,[])
        chunks=sorted(set(chunks)); merged=[]
        for a,b in chunks:
            if not merged or a>merged[-1][1]: merged.append([a,b])
            else: merged[-1][1]=max(merged[-1][1],b)
        return [(a,b) for a,b in merged]

class RemoteBGZF:
    def __init__(self,url,session=None): self.url=url; self.s=session or requests.Session()
    def get(self,a,b,tries=10):
        for i in range(tries):
            try:
                r=self.s.get(self.url,headers={'Range':f'bytes={a}-{b}'},timeout=60)
                if r.status_code not in (200,206): raise RuntimeError(f'HTTP {r.status_code}')
                return r.content
            except Exception:
                if i==tries-1: raise
                time.sleep(min(1.2*(i+1),5))
    def iter_blocks(self,comp_start,comp_stop,max_blocks=20,start_voff=0):
        start=comp_start; produced=0
        while start<=comp_stop and produced<max_blocks:
            want=min(262144, max(65536, comp_stop-start+1))
            data=self.get(start,start+want-1)
            o=0
            while o+18<=len(data) and produced<max_blocks:
                if data[o:o+2]!=b'\x1f\x8b': raise RuntimeError(f'not BGZF at {start+o}')
                xlen=struct.unpack_from('<H',data,o+10)[0]; p=o+12; bsize=None
                while p+4<=o+12+xlen:
                    si1,si2,slen=struct.unpack_from('<BBH',data,p)
                    if si1==66 and si2==67 and slen==2:
                        bsize=struct.unpack_from('<H',data,p+4)[0]+1; break
                    p+=4+slen
                if bsize is None: raise RuntimeError('no BSIZE')
                if o+bsize>len(data): break
                blk=data[o:o+bsize]
                payload=zlib.decompress(blk,16+zlib.MAX_WBITS)
                yield start+o,bsize,payload,0
                produced+=1; o+=bsize; start+=bsize
            if o==0: raise RuntimeError('no progress')

def iter_region(url,tbi_url,chrom,start,end,limit=None,tbi_data=None):
    if tbi_data is None:
        tbi_data=requests.get(tbi_url,timeout=60).content
    idx=TabixIndex(tbi_data); chunks_raw=idx.chunks(chrom,start,end); chunks=chunks_raw
    coal=[]
    for a,b in chunks:
        if coal and (a>>16) <= (coal[-1][1]>>16)+16: coal[-1][1]=max(coal[-1][1],b)
        else: coal.append([a,b])
    bg=RemoteBGZF(url); n=0; chrom=str(chrom).replace('chr','')
    for a_coal,b_coal in coal:
        cs=a_coal>>16; ce=b_coal>>16
        voff=0
        for co,cl,payload,_ in bg.iter_blocks(cs,ce,max_blocks=60):
            if co>ce+65536: break
            for line in payload.splitlines(keepends=True):
                line_start=voff; voff+=len(line)
                f=line.decode(errors='replace').rstrip('\n\r').split('\t')
                if len(f)==11 and idx.col_seq>=11: f=[]
                if len(f)<=max(idx.col_seq,idx.col_beg,idx.col_end): continue
                try: c=f[idx.col_seq].replace('chr',''); p=int(f[idx.col_beg])
                except Exception: continue
                pe=int(f[idx.col_end]) if f[idx.col_end].isdigit() else p
                for a_coal2,b_coal2 in chunks_raw:
                    if c==chrom and p<=end and pe>=start and a_coal2 <= (co<<16)+line_start < b_coal2:
                        yield f
                        n+=1
                        if limit and n>=limit:return
