import sys, json, gzip, collections
sys.path.insert(0,'/app/analysis')
import numpy as np
from Bio.Seq import Seq
K=20
BASES=np.full(256,4,dtype=np.uint8)
for ch,code in zip(b"ACGTacgt",[0,1,2,3,0,1,2,3]): BASES[ch]=code
def hashes(seqs,step=1):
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
kd=json.load(open("/app/analysis/abl1_kinase_cdna.json"))["kd_cdna"]
kdset=np.unique(hashes([kd[i:i+K] for i in range(len(kd)-K+1)],1).ravel())
kd_codes=BASES[np.frombuffer(kd.encode(),dtype=np.uint8)]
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
    except (EOFError,OSError): pass
    if reads: yield reads
def best_align(s):
    """return (offset_in_kd, n_mismatch, strand) for ungapped alignment"""
    out=[]
    for strand,seq in (("+",s),("-",revcomp(s))):
        c=BASES[np.frombuffer(seq.encode(),dtype=np.uint8)]
        if (c==4).any(): c=c.copy(); c[c==4]=5
        win=np.lib.stride_tricks.sliding_window_view(kd_codes,len(c))
        mm=(win!=c).sum(1)
        j=int(mm.argmin())
        out.append((j,int(mm[j]),strand))
    out.sort(key=lambda t:t[1])
    return out[0]
def pileup(paths,step=5):
    depth=np.zeros(len(kd),dtype=np.int64)
    mm=collections.defaultdict(lambda: collections.Counter())
    nreads=0; ncand=0; naligned=0
    for p in paths:
        for batch in iter_fastq(p):
            L=len(batch[0]); keep=[r for r in batch if len(r)==L]
            if not keep: continue
            nreads+=len(keep)
            H=hashes(keep,step); Hr=hashes([revcomp(r) for r in keep],step)
            hit=np.maximum(np.isin(H,kdset).sum(1),np.isin(Hr,kdset).sum(1))
            for i in np.where(hit>=1)[0]:
                ncand+=1
                off,nmm,strand=best_align(keep[i])
                if nmm>3: continue
                naligned+=1
                s=keep[i] if strand=="+" else revcomp(keep[i])
                for r in range(len(s)):
                    rp=off+r
                    if rp>=len(kd): break
                    depth[rp]+=1
                    if s[r]!=kd[rp]: mm[rp][s[r]]+=1
    return nreads,ncand,naligned,depth,mm
if __name__=="__main__":
    paths=sys.argv[1:]
    nreads,ncand,naligned,depth,mm=pileup(paths)
    print("reads scanned: %d ; candidate reads: %d ; aligned (<=3 mismatches): %d"%(nreads,ncand,naligned))
    print("kinase-domain depth: median %.1f, mean %.1f, min %d, max %d, positions with depth>=8: %d/%d"%(
        np.median(depth),depth.mean(),depth.min(),depth.max(),(depth>=8).sum(),len(kd)))
    calls=[]
    for rp,cnt in sorted(mm.items()):
        if depth[rp]>=8:
            for alt,c in cnt.items():
                if c/depth[rp]>=0.2: calls.append((rp,kd[rp],alt,c,int(depth[rp]),round(c/depth[rp],2)))
    print("variant calls (>=20%% alt, depth>=8): %d"%len(calls))
    for rp,refb,alt,c,d,af in calls[:30]:
        print("   cDNA %d (protein %d): %s>%s %d/%d = %.2f"%(rp,229+rp//3,refb,alt,c,d,af))
    t=(315-229)*3
    print("\nT315 codon cDNA %d-%d ref=%s depth=%s ; mismatches=%s"%(t,t+2,kd[t:t+3],depth[t:t+3].tolist(),
          {k:dict(v) for k,v in mm.items() if t<=k<t+3}))
    print("D381/F382 (DFG) cDNA %d-%d depth=%s"%( (381-229)*3,(383-229)*3, depth[(381-229)*3:(383-229)*3].tolist()))
    np.save("/app/analysis/kd_depth_%s.npy"%paths[0].split("/")[-1].split("_")[0],depth)
