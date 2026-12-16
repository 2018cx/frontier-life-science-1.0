"""Minimal remote tabix over HTTP using the .tbi index and byte ranges."""
import gzip,struct,requests

def read_tbi(path):
    raw=open(path,'rb').read()
    if raw[:4]!=b'TBI\x01': raw=gzip.decompress(raw)
    assert raw[:4]==b'TBI\x01',raw[:4]
    n_ref,=struct.unpack_from('<i',raw,4)
    o=24                                # after 4 config ints
    o+=1+(4-((o+1)&3))                  # NUL-closed/padded meta character
    skip,=struct.unpack_from('<i',raw,o);o+=4
    l_nm,=struct.unpack_from('<i',raw,o);o+=4
    names=raw[o:o+l_nm].split(b'\0'); names=[x.decode() for x in names if x]
    o+=l_nm; refs={}
    for name in names:
        n_bin,=struct.unpack_from('<i',raw,o);o+=4; bins={}
        for _ in range(n_bin):
            b,nc=struct.unpack_from('<Ii',raw,o);o+=8
            chunks=[struct.unpack_from('<QQ',raw,o+16*i) for i in range(nc)];o+=16*nc
            bins[b]=chunks
        n_intv,=struct.unpack_from('<i',raw,o);o+=4+8*n_intv
        refs[name]=bins
    return refs

def reg2bins(beg,end):
    # tabix uses 0-based half-open coordinates; beg at least 1
    end-=1; bins=[0]; beg=max(1,beg)
    for k in range(1+ (beg>>26), 1+(end>>26)+1): bins.append((1<<15)+k)
    for k in range(1+ (beg>>23), 1+(end>>23)+1):
        for j in range(1+((beg>>20)&7),1+((end>>20)&7)+1): bins.append((1<<12)+(k<<3)+j)
    for k in range(1+ (beg>>20), 1+(end>>20)+1):
        for j in range(1+((beg>>17)&7),1+((end>>17)&7)+1): bins.append((1<<9)+(k<<6)+(j<<3))
        # Correct recursion is done explicitly below by htslib formula.
    return _canonical(beg,end)

def _canonical(beg,end):
    bins=[0]; end-=1
    for k in range(1+(beg>>26),1+(end>>26)+1): bins.append(k)
    for k in range(1+(beg>>23),1+(end>>23)+1):
        for l in range(1+((beg>>20)&7),1+((end>>20)&7)+1): bins.append((k<<3)+l)
    for k in range(1+(beg>>20),1+(end>>20)+1):
        for l in range(1+((beg>>17)&7),1+((end>>17)&7)+1):
            for m in range(1+((beg>>14)&7),1+((end>>14)&7)+1): bins.append((k<<6)+(l<<3)+m)
    for k in range(1+(beg>>17),1+(end>>17)+1):
        for l in range(1+((beg>>14)&7),1+((end>>14)&7)+1):
            for m in range(1+((beg>>11)&7),1+((end>>11)&7)+1):
                for n in range(1+((beg>>8)&7),1+((end>>8)&7)+1): bins.append((k<<9)+(l<<6)+(m<<3)+n)
    for k in range(1+(beg>>14),1+(end>>14)+1):
        for l in range(1+((beg>>11)&7),1+((end>>11)&7)+1):
            for m in range(1+((beg>>8)&7),1+((end>>8)&7)+1):
                for n in range(1+((beg>>5)&7),1+((end>>5)&7)+1):
                    for p in range(1+((beg>>2)&7),1+((end>>2)&7)+1):
                        for q in range(1+(beg&3),1+(end&3)+1): bins.append((k<<15)+(l<<12)+(m<<9)+(n<<6)+(p<<3)+q)
    return sorted(set(bins))

class RemoteBGZF:
    def __init__(self,url):self.url=url;self.cache={};self.s=requests.Session()
    def block(self,off):
        if off in self.cache:return self.cache[off]
        # Get enough for maximum BGZF block; retry short reads.
        for attempt in range(8):
            r=self.s.get(self.url,headers={'Range':f'bytes={off}-{off+65535}'},timeout=30);r.raise_for_status();d=r.content
            if len(d)>=18 and d[:2]==b'\x1f\x8b':
                xlen=struct.unpack_from('<H',d,10)[0]; sub=d[12:12+xlen]; pos=0;bsize=None
                while pos+4<=len(sub):
                    si1,si2,sl=sub[pos],sub[pos+1],struct.unpack_from('<H',sub,pos+2)[0]
                    if si1==66 and si2==67:bsize=struct.unpack_from('<H',sub,pos+4)[0]
                    pos+=4+sl
                if bsize is not None and len(d)>=bsize+1:
                    block=d[:bsize+1]; virt=(off<<16)|65536; self.cache[off]=(block,gzip.decompress(block));return self.cache[off]
        raise IOError(f'could not read block at {off}')
    def read(self,chunks):
        for a,b in chunks:
            off=a>>16; lo=a&65535
            while ((off<<16)|lo)<b:
                block,data=self.block(off)
                piece=data[lo:]
                yield piece
                off+=len(block);lo=0

def query_lines(url,index,contig,start,end,header=True):
    idx=read_tbi(index)
    if contig not in idx:
        candidates=[x for x in idx if x.replace('chr','')==contig.replace('chr','')]
        if not candidates:raise KeyError((contig,idx.keys()))
        contig=candidates[0]
    bins=reg2bins(start,end)
    chunks=[]
    for bn in bins:chunks+=idx[contig].get(bn,[])
    if not chunks:return []
    chunks.sort(); merged=[]
    for a,b in chunks:
        if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    text=''.join(RemoteBGZF(url).read(merged)).splitlines()
    out=[]
    for i,line in enumerate(text):
        if header and i==0:continue
        fs=line.split('\t');pos=int(fs[1]);s,ep=(map(int,fs[2].split('-'))) if '-' in fs[2] else (pos,pos+1)
        if s<end and ep>=start:out.append(line)
    return out
