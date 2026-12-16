"""Fast chimeric-read scan: sample every 8th 20-mer of each read (both strands)."""
import sys, os, json, gzip, time
import numpy as np
K=20; STEP=8
BASES=np.full(256,4,dtype=np.uint8)
for ch,code in zip(b"ACGTacgt",[0,1,2,3,0,1,2,3]): BASES[ch]=code
def hashes(seqs,step=STEP):
    n=len(seqs); L=len(seqs[0])
    arr=np.frombuffer("".join(seqs).encode(),dtype=np.uint8).reshape(n,L)
    codes=BASES[arr]
    pos=list(range(0,L-K+1,step))
    h=np.zeros((n,len(pos)),dtype=np.uint64)
    for j in range(K):
        h=(h<<np.uint64(2))|codes[:,[p+j for p in pos]].astype(np.uint64)
    inv=(codes==4)
    bad=np.zeros((n,len(pos)),dtype=bool)
    for i,p in enumerate(pos):
        bad[:,i]=inv[:,p:p+K].any(axis=1)
    h[bad]=np.uint64(0xFFFFFFFFFFFFFFFF)
    return h,pos
def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn","TGCAtgcaNn"))[::-1]
def iter_fastq(path,batch=40000):
    reads=[]
    try:
        with gzip.open(path,"rt") as f:
            while True:
                h=f.readline()
                if not h: break
                s=f.readline().strip(); f.readline(); f.readline()
                if not s: break
                reads.append(s)
                if len(reads)>=batch: yield reads; reads=[]
    except (EOFError,OSError):
        pass
    if reads: yield reads
def build():
    bcr=json.load(open("/app/analysis/BCR_cdna.txt"))["seq"]
    bm=json.load(open("/app/analysis/BCR_ensembl_canonical.json"))
    bcr=bcr[:sum(e[1]-e[0]+1 for e in bm["exons"])]
    a1b=json.load(open("/app/analysis/ABL1_1b.json"))
    a1a=json.load(open("/app/analysis/ABL1_cdna.txt"))["seq"]
    m1a=json.load(open("/app/analysis/ABL1_ensembl_canonical.json"))
    a1a=a1a[:sum(e[1]-e[0]+1 for e in m1a["exons"])]
    idx={}
    for name,seq in [("BCR",bcr),("ABL1",a1b["cdna"]),("ABL1",a1a)]:
        H,_=hashes([seq[i:i+K] for i in range(len(seq)-K+1)],step=1)
        for hv in H.ravel():
            idx.setdefault(int(hv),set()).add(name)
    bcr_h=np.sort(np.array([h for h,g in idx.items() if "BCR" in g and "ABL1" not in g],dtype=np.uint64))
    abl_h=np.sort(np.array([h for h,g in idx.items() if "ABL1" in g and "BCR" not in g],dtype=np.uint64))
    ex=a1b["exon_seqs"]; pos=0; bex=[]
    for (s,e,i) in bm["exons"]:
        L=e-s+1; bex.append(bcr[pos:pos+L]); pos+=L
    def ks(seq):
        return np.unique(hashes([seq[i:i+K] for i in range(len(seq)-K+1)],step=1)[0].ravel())
    reg={"ABL1_exon1":ks(ex[0]),"ABL1_exon2_a2":ks(ex[1]),"ABL1_kinase":ks(ex[3]),
         "ABL1_3UTR":ks(ex[-1][-1500:]),"BCR_exon1":ks(bex[0]),"BCR_exon13":ks(bex[12]),"BCR_exon14":ks(bex[13])}
    return bcr_h,abl_h,reg,{"BCR":bcr,"ABL1":a1b["cdna"],"ABL1_1a":a1a,"BCR_exons":bex,"ABL1_exons":ex}
def scan(path,bcr_h,abl_h,reg):
    n=0; nb=0; na=0; chim=[]; rc={k:0 for k in reg}
    for batch in iter_fastq(path):
        L=len(batch[0]); keep=[r for r in batch if len(r)==L]
        if not keep: continue
        n+=len(keep)
        H,_=hashes(keep); Hr,_=hashes([revcomp(r) for r in keep])
        mb=np.maximum(np.isin(H,bcr_h).sum(1),np.isin(Hr,bcr_h).sum(1))
        ma=np.maximum(np.isin(H,abl_h).sum(1),np.isin(Hr,abl_h).sum(1))
        nb+=int((mb>=3).sum()); na+=int((ma>=3).sum())
        for k,v in reg.items():
            rc[k]+=int(((np.isin(H,v).sum(1)>=3)|(np.isin(Hr,v).sum(1)>=3)).sum())
        idx=np.where((mb>=3)&(ma>=3))[0]
        for i in idx: chim.append(keep[i])
    return {"n_reads":n,"bcr_reads":nb,"abl_reads":na,"regions":rc,"n_chimeric":len(chim)},chim
if __name__=="__main__":
    bcr_h,abl_h,reg,refs=build()
    print("index sizes",len(bcr_h),len(abl_h),flush=True)
    samples={"SRR10446444":"BM1","SRR10446445":"BM2","SRR10446446":"BM3","SRR10446447":"BM4",
             "SRR10446448":"CP1","SRR10446449":"CP2","SRR10446450":"CP3"}
    out={}
    for acc,name in samples.items():
        agg={"n_reads":0,"bcr_reads":0,"abl_reads":0,"n_chimeric":0}; rc={k:0 for k in reg}; chim=[]
        for mate in (1,2):
            t0=time.time()
            st,c=scan(f"/app/analysis/reads/{acc}_{mate}.fastq.gz",bcr_h,abl_h,reg)
            for k in agg: agg[k]+=st[k]
            for k in rc: rc[k]+=st["regions"][k]
            chim+=c
            print(f"  {name} mate{mate}: {st['n_reads']} reads, BCR {st['bcr_reads']}, ABL1 {st['abl_reads']}, chim {st['n_chimeric']} ({time.time()-t0:.0f}s)",flush=True)
        agg["regions"]=rc; agg["chim"]=chim; out[name]=agg
        print(name,agg["n_reads"],agg["bcr_reads"],agg["abl_reads"],agg["n_chimeric"],rc,flush=True)
        json.dump(out,open("/app/analysis/fast_scan.json","w"))
