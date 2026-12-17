"""Extract the local gnomAD v4.1 exome window; use TBI linear offsets and BGZF range requests."""
import struct, gzip,io,zlib
from fetch import *
import pandas as pd
u='https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz'
f=gzip.open(get('gnomad.tbi',u+'.tbi'),'rb'); assert f.read(4)==b'TBI\1'
def I():return struct.unpack('<i',f.read(4))[0]
params=[I() for _ in range(8)];assert f.read(params[-1]).split(b'\0')[0]==b'chr1'
for _ in range(I()):
    I(); f.read(16*I())
lin=[struct.unpack('<Q',f.read(8))[0] for _ in range(I())]
lo,hi=155289000,155302000
first,last=lin[lo>>14]>>16,(lin[1+(hi>>14)]>>16)+131072
print('gnomAD 4.1 exome bytes on chr1',first,last,last-first,flush=True)
def part(p):
    end=min(last,p+2097151);path=raw/f'exome{p}.bgzpart'
    if not path.exists():
        for i in range(5):
            try:
                r=requests.get(u,headers={'Range':f'bytes={p}-{end}'},timeout=30); assert r.status_code==206 and len(r.content)==end-p+1
                path.write_bytes(r.content);break
            except Exception:
                if i==4:raise
    return p,path.read_bytes()
res=sorted(many(part,range(first,last+1,2097152),4));data=b''.join(d for p,d in res);assert len(data)==last-first+1
b=[];p=0
while p+18<len(data):
    n=1+struct.unpack('<H',data[p+16:p+18])[0]
    if p+n>len(data): break
    b.append(gzip.decompress(data[p:p+n]));p+=n
lines=b''.join(b).split(b'\n')[1:-1];print('window',lines[0][:45],lines[-1][:45]);assert int(lines[0].split(b'\t')[1])<lo and int(lines[-1].split(b'\t')[1])>hi
out=[]
for line in lines:
    c,pos,id_,ref,alt,q,filt,info=line.decode().split('\t')[:8]
    if not lo<=int(pos)<=hi:continue
    inf={v.split('=')[0]:v.split('=')[-1] for v in info.split(';')}
    out.append(dict(pos=int(pos),ref=ref,alt=alt,filters=filt,**{k:inf.get(k) for k in ['AC','AN','AF','nhomalt','AF_grpmax','grpmax']}))
df=pd.DataFrame(out);print(df.shape,df.filters.value_counts().head(),df.nlargest(1,'pos').to_string(index=False)); df.to_csv(tab/'gnomad.tsv',sep='\t',index=False)
