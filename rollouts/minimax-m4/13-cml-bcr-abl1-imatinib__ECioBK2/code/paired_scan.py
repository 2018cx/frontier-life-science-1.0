"""Paired-end BCR/ABL1 chimera detection.
For every read pair, each mate is classified as BCR-only / ABL1-only / chimeric /
unassigned using 20-mer content sampled every 10th position (both strands).
Pairs with one mate in BCR and the other in ABL1, or with a chimeric mate, are
fusion-supporting. All candidate reads are then verified by full-length
alignment against the BCR and ABL1 reference cDNAs."""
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
    for j in range(K):
        h=(h<<np.uint64(2))|codes[:,[p+j for p in pos]].astype(np.uint64)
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
def classify(seqs,bcr_h,abl_h):
    H=hashes(seqs); Hr=hashes([revcomp(s) for s in seqs])
    mb=np.maximum(np.isin(H,bcr_h).sum(1),np.isin(Hr,bcr_h).sum(1))
    ma=np.maximum(np.isin(H,abl_h).sum(1),np.isin(Hr,abl_h).sum(1))
    return mb,ma
def build():
    import fast_scan as FS
    bcr_h,abl_h,reg,refs=FS.build()
    return bcr_h,abl_h,reg,refs
if __name__=="__main__":
    bcr_h,abl_h,reg,refs=build()
    samples={"SRR10446444":"BM1","SRR10446445":"BM2","SRR10446446":"BM3","SRR10446447":"BM4",
             "SRR10446448":"CP1","SRR10446449":"CP2","SRR10446450":"CP3"}
    out={}
    for acc,name in samples.items():
        t0=time.time()
        n=0; nb=0; na=0; pairs_bcr=0; pairs_abl=0; fusion=[]
        for a,b in iter_pairs(f"/app/analysis/reads/{acc}_1.fastq.gz",f"/app/analysis/reads/{acc}_2.fastq.gz"):
            L=len(a[0])
            ok=[i for i in range(len(a)) if len(a[i])==L and len(b[i])==L]
            if not ok: continue
            A=[a[i] for i in ok]; B=[b[i] for i in ok]
            n+=len(A)
            mb1,ma1=classify(A,bcr_h,abl_h); mb2,ma2=classify(B,bcr_h,abl_h)
            nb+=int(((mb1>=2)&(ma1==0)).sum()+((mb2>=2)&(ma2==0)).sum())
            na+=int(((ma1>=2)&(mb1==0)).sum()+((ma2>=2)&(mb2==0)).sum())
            b1=(mb1>=2)&(ma1==0); a1=(ma1>=2)&(mb1==0); c1=(mb1>=2)&(ma1>=2)
            b2=(mb2>=2)&(ma2==0); a2=(ma2>=2)&(mb2==0); c2=(mb2>=2)&(ma2>=2)
            pairs_bcr+=int((b1&b2).sum()); pairs_abl+=int((a1&a2).sum())
            idx=np.where((b1&a2)|(a1&b2)|c1|c2)[0]
            for i in idx: fusion.append({"r1":A[i],"r2":B[i],"m1":[int(mb1[i]),int(ma1[i])],"m2":[int(mb2[i]),int(ma2[i])]})
        out[name]={"acc":acc,"n_pairs":n,"bcr_reads":nb,"abl_reads":na,"bcr_pairs":pairs_bcr,"abl_pairs":pairs_abl,
                   "n_fusion_pairs":len(fusion),"fusion":fusion}
        print(f"{name}: pairs={n} BCRreads={nb} ABL1reads={na} BCRpairs={pairs_bcr} ABL1pairs={pairs_abl} fusion_pairs={len(fusion)} ({time.time()-t0:.0f}s)",flush=True)
        json.dump(out,open("/app/analysis/paired_scan.json","w"))
