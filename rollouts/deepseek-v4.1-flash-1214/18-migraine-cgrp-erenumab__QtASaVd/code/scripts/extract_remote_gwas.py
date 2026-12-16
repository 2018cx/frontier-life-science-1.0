#!/usr/bin/env python3
import subprocess,sys,time,os,csv,json,math
sys.path.insert(0,'/app/analysis/scripts')
from remote_gwas import rng,SIZE
OUT='/app/analysis/outputs'
os.makedirs(OUT,exist_ok=True)

def line_at(off):
    # locate a complete data line beginning just after the first newline
    b=rng(max(0,off-64),min(SIZE-1,off+32768))
    lines=b.split(b'\n')
    for z in lines[1:]:
        t=z.split(b'\t')
        if len(t)>=7 and t[0]!=b'chromosome':
            try:return (int(t[0]),int(t[1]))
            except:pass
    raise RuntimeError('no line')
def lower_bound(target):
    lo,hi=0,SIZE
    while hi-lo>400000:
        mid=(lo+hi)//2
        v=line_at(mid)
        if v<target:lo=mid
        else:hi=mid
    base=max(0,lo-400000); end=min(SIZE-1,hi+400000)
    b=rng(base,end)
    p=b.find(b'\n')+1
    while p < len(b):
        q=b.find(b'\n',p)
        if q<0:q=len(b)
        z=b[p:q]; t=z.split(b'\t')
        if len(t)>=7:
            try:v=(int(t[0]),int(t[1]))
            except:v=None
            if v is not None and v>=target:return base+p
        p=q+1
    raise RuntimeError(('boundary',target))
def extract(name,start,end):
    a=lower_bound(start); b=lower_bound(end)
    data=rng(a,b+2000)
    # first line may partial; trim before first newline
    data=data[data.find(b'\n')+1:]
    rows=[]
    for z in data.split(b'\n'):
        t=z.split(b'\t')
        if len(t)>=7 and t[0]!=b'chromosome':
            try:
                ch=int(t[0]); pos=int(t[1])
                if (ch,pos)<start or (ch,pos)>=end:continue
                rows.append((ch,pos,t[2].decode(),t[3].decode(),t[4].decode(),t[5].decode(),t[6].decode()))
            except:pass
    p=f'{OUT}/{name}.tsv'
    with open(p,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['chr','pos','variant_id','effect_allele','other_allele','p_value','odds_ratio']);w.writerows(rows)
    print(name,'bytes',a,b,b-a,'rows',len(rows),'first',rows[0] if rows else None,'last',rows[-1] if rows else None,flush=True)
if __name__=='__main__':
    specs=[('calca_wide',(11,13000000),(11,17000000)),('calcrl_wide',(2,185000000),(2,190000000)),('ramp1_wide',(2,235000000),(2,241000000))]
    for x,s,e in specs:extract(x,s,e)
