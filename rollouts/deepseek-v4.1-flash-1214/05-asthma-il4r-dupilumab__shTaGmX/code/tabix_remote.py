import gzip,struct,requests,zlib,time

def load_index(path_or_url):
    if '://' in path_or_url:raw=requests.get(path_or_url,timeout=120).content
    else:raw=open(path_or_url,'rb').read()
    d=gzip.decompress(raw);off=4
    n_ref,fmt,cs,cb,ce,meta,skip,lnm=struct.unpack_from('<8i',d,off);off+=32
    names=[]
    for _ in range(n_ref):z=d.index(0,off);names.append(d[off:z].decode());off=z+1
    refs=[]
    for _ in range(n_ref):
        nbin=struct.unpack_from('<i',d,off)[0];off+=4;bins={}
        for j in range(nbin):
            b,n=struct.unpack_from('<Ii',d,off);off+=8
            chunks=[struct.unpack_from('<QQ',d,off+16*k) for k in range(n)];off+=16*n;bins[b]=chunks
        ni=struct.unpack_from('<i',d,off)[0];off+=4
        lin=list(struct.unpack_from('<'+'Q'*ni,d,off));off+=8*ni;refs.append((bins,lin))
    return names,refs

def reg2bins(beg,end):
    end-=1;out=[0];s=1+(beg>>26)
    for k in range(s,1+(end>>26)+1):out.append(k)
    for shift,base in [(23,9),(20,73),(17,585),(14,4681)]:
        s=1+(beg>>shift)
        for k in range(s,1+(end>>shift)+1):out.append(k+base)
    return out

def bgzf_decompress(data):
    out=[];i=0
    while i+18<=len(data) and data[i:i+4]==b'\x1f\x8b\x08\x04':
        bsize=struct.unpack_from('<H',data,i+16)[0]+1
        if i+bsize>len(data):break
        b=data[i:i+bsize]
        out.append(zlib.decompress(b[18:-8],-15));i+=bsize
    return b''.join(out)

def query(url,idxpath,chrom,beg,end):
    names,refs=load_index(idxpath);ix=names.index(chrom);bins,lin=refs[ix]
    chunks=[]
    for b in reg2bins(beg,end):chunks.extend(bins.get(b,[]))
    chunks=sorted(chunks);merged=[]
    for s,e in chunks:
        if merged and s<=merged[-1][1]:merged[-1]=(merged[-1][0],max(e,merged[-1][1]))
        else:merged.append((s,e))
    out=b''
    for vs,ve in merged:
        ps=vs>>16;pe=(ve>>16)+1
        for attempt in range(5):
            r=requests.get(url,headers={'Range':f'bytes={ps}-{pe+65536}'},timeout=120)
            if r.status_code==206 and r.content[:4]==b'\x1f\x8b\x08\x04':break
            time.sleep(1)
        r.raise_for_status();out+=bgzf_decompress(r.content)
    lines=out.decode(errors='replace').splitlines();hdr=[x for x in lines if x.startswith('#')];data=[]
    for x in lines:
        if not x or x.startswith('#'):continue
        p=x.split('\t')
        if len(p)>2:
            pc=1 if p[1].isdigit() and not p[2].isdigit() else 2
            if pc < len(p) and p[pc].isdigit() and beg < int(p[pc]) <= end:data.append(x)
    return hdr,data
