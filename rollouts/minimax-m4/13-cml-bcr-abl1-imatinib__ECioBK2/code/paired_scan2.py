"""Sensitive paired-end BCR/ABL1 chimera scan (candidate collection; verification is separate)."""
import sys, os, json, gzip, time
import numpy as np
K=20; STEP=10
BASES=np.full(256,4,dtype=np.uint8)
for ch,code in zip(b"ACGTacgt",[0,1,2,3,0,1,2,3]): BASES[ch]=code
def hashes(seqs,step=STEP):
    n=len(seqs); L=len(seqs[0])
    arr=np.frombuffer("".join(seqs).encode(),dtype=np.uint8).reshape(n,L)
    codes=BASES[arr]; pos=list(range(0,L-K+1,step))
    h=np.zeros((n,len(pos)),dtype=np.uint64)
    for j in range(K): h=(h<<np.uint64(2))|codes[:,[p+j for p in pos]].astype(np.uint64)
    inv=(codes==4); bad=np.zeros((n,len(pos)),dtype=bool)
    for i,p in enumerate(pos): bad[:,i]=inv[:,p:p+K].any(axis=1)
    h[bad]=np.uint64(0xFFFFFFFFFFFFFFFF)
    return h
def revcomp(s): return s.translate(str.maketrans("ACGTacgtNn","TGCAtgcaNn"))[::-1]
def iter_pairs(p1,p2,batch=40000):
    a=[];b=[]
    try:
        f1=gzip.open(p1,"rt"); f2=gzip.open(p2,"rt")
        while True:
            h1=f1.readline()
            if not h1: break
            s1=f1.readline().strip(); f1.readline(); f1.readline()
            h2=f2.readline(); s2=f2.readline().strip(); f2.readline(); f2.readline()
            if not s1 or not s2: break
            a.append(s1); b.append(s2)
            if len(a)>=batch: yield a,b; a=[];b=[]
    except (EOFError,OSError): pass
    if a: yield a,b
def cls(seqs,bcr_h,abl_h):
    H=hashes(seqs); Hr=hashes([revcomp(s) for s in seqs])
    return (np.maximum(np.isin(H,bcr_h).sum(1),np.isin(Hr,bcr_h).sum(1)),
            np.maximum(np.isin(H,abl_h).sum(1),np.isin(Hr,abl_h).sum(1)))
if __name__=="__main__":
    import fast_scan as FS
    bcr_h,abl_h,reg,refs=FS.build()
    samples={"SRR10446444":"BM1","SRR10446445":"BM2","SRR10446446":"BM3","SRR10446447":"BM4",
             "SRR10446448":"CP1","SRR10446449":"CP2","SRR10446450":"CP3"}
    out={}
    for acc,name in samples.items():
        t0=time.time(); n=0; nb=0; na=0; mixed=[]; disc=[]
        for A,B in iter_pairs(f"/app/analysis/reads/{acc}_1.fastq.gz",f"/app/analysis/reads/{acc}_2.fastq.gz"):
            L=len(A[0]); ok=[i for i in range(len(A)) if len(A[i])==L and len(B[i])==L]
            if not ok: continue
            A=[A[i] for i in ok]; B=[B[i] for i in ok]; n+=len(A)
            mb1,ma1=cls(A,bcr_h,abl_h); mb2,ma2=cls(B,bcr_h,abl_h)
            nb+=int(((mb1>=2)&(ma1==0)).sum()+((mb2>=2)&(ma2==0)).sum())
            na+=int(((ma1>=2)&(mb1==0)).sum()+((ma2>=2)&(mb2==0)).sum())
            m=np.where(((mb1>=1)&(ma1>=1))|((mb2>=1)&(ma2>=1)))[0]
            for i in m: mixed.append({"r1":A[i],"r2":B[i],"m1":[int(mb1[i]),int(ma1[i])],"m2":[int(mb2[i]),int(ma2[i])]})
            d=np.where(((mb1>=3)&(ma1<=1)&(ma2>=3)&(mb2<=1))|((ma1>=3)&(mb1<=1)&(mb2>=3)&(ma2<=1)))[0]
            for i in d: disc.append({"r1":A[i],"r2":B[i],"m1":[int(mb1[i]),int(ma1[i])],"m2":[int(mb2[i]),int(ma2[i])]})
        out[name]={"acc":acc,"n_pairs":n,"bcr_reads":nb,"abl_reads":na,"n_mixed":len(mixed),"n_discordant":len(disc),
                   "mixed":mixed,"discordant":disc}
        print(f"{name}: pairs={n} BCRreads={nb} ABL1reads={na} mixed_reads={len(mixed)} discordant_pairs={len(disc)} ({time.time()-t0:.0f}s)",flush=True)
        json.dump(out,open("/app/analysis/paired_scan2.json","w"))
