"""Unbiased BCR/ABL1 chimeric-read detection from raw RNA-seq reads.
Method: 20-mer hash index of the BCR and ABL1 reference cDNAs; each read is
scanned (both strands) and scored for BCR-only and ABL1-only k-mer content.
Reads carrying k-mers from both genes are chimeric; their breakpoint is then
resolved to single-nucleotide resolution by locating the last BCR k-mer and
the first ABL1 k-mer in the read."""
import sys, os, json, gzip, time
import numpy as np

K=20
BASES=np.full(256,4,dtype=np.uint8)
for ch,code in zip(b"ACGTacgt",[0,1,2,3,0,1,2,3]): BASES[ch]=code

def hashes_from_seqs(seqs):
    """seqs: list of equal-length str -> (n, L-K+1) uint64 hashes"""
    n=len(seqs); L=len(seqs[0])
    arr=np.frombuffer("".join(seqs).encode(),dtype=np.uint8).reshape(n,L)
    codes=BASES[arr]
    h=np.zeros((n,L-K+1),dtype=np.uint64)
    for j in range(K):
        h=(h<<np.uint64(2))|codes[:,j:j+L-K+1].astype(np.uint64)
    invalid=(codes==4)
    c=np.cumsum(invalid,axis=1,dtype=np.int32)
    win=c[:,K-1:]-np.concatenate([np.zeros((n,1),dtype=np.int32),c[:,:L-K]],axis=1)
    h[win>0]=np.uint64(0xFFFFFFFFFFFFFFFF)
    return h

def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn","TGCAtgcaNn"))[::-1]

def build_index():
    bcr=json.load(open("/app/analysis/BCR_cdna.txt"))["seq"]
    meta=json.load(open("/app/analysis/BCR_ensembl_canonical.json"))
    bcr=bcr[:sum(e[1]-e[0]+1 for e in meta["exons"])]
    a1b=json.load(open("/app/analysis/ABL1_1b.json"))
    a1a=json.load(open("/app/analysis/ABL1_cdna.txt"))["seq"]
    m1a=json.load(open("/app/analysis/ABL1_ensembl_canonical.json"))
    a1a=a1a[:sum(e[1]-e[0]+1 for e in m1a["exons"])]
    idx={}
    for name,seq in [("BCR",bcr),("ABL1_1b",a1b["cdna"]),("ABL1_1a",a1a)]:
        for i in range(len(seq)-K+1):
            km=seq[i:i+K]
            if "N" in km: continue
            hv=hashes_from_seqs([km])[0,0]
            idx.setdefault(int(hv),set()).add(name)
    bcr_h=np.sort(np.array([h for h,g in idx.items() if "BCR" in g and not any(x.startswith("ABL1") for x in g)],dtype=np.uint64))
    abl_h=np.sort(np.array([h for h,g in idx.items() if any(x.startswith("ABL1") for x in g) and "BCR" not in g],dtype=np.uint64))
    return bcr_h,abl_h,{"BCR":bcr,"ABL1_1b":a1b["cdna"],"ABL1_1a":a1a}

def iter_fastq(path, max_reads=None, batch=20000):
    reads=[]; n=0
    try:
        with gzip.open(path,"rt") as f:
            while True:
                h=f.readline()
                if not h: break
                s=f.readline().strip()
                f.readline(); f.readline()
                if not s: break
                reads.append(s); n+=1
                if max_reads and n>=max_reads: break
                if len(reads)>=batch:
                    yield reads; reads=[]
    except (EOFError, OSError) as e:
        pass
    if reads: yield reads

def scan(path, bcr_h, abl_h, max_reads=None):
    stats={"n_reads":0,"n_bcr_only":0,"n_abl_only":0,"n_chimeric":0}
    chim=[]
    for batch in iter_fastq(path,max_reads):
        L=len(batch[0])
        keep=[r for r in batch if len(r)==L]
        if not keep: continue
        H=hashes_from_seqs(keep)
        Hr=hashes_from_seqs([revcomp(r) for r in keep])
        for tag,HH in (("fwd",H),("rev",Hr)):
            m_b=np.isin(HH,bcr_h); m_a=np.isin(HH,abl_h)
            nb=m_b.sum(1); na=m_a.sum(1)
            if tag=="fwd":
                stats["n_reads"]+=len(keep)
                stats["n_bcr_only"]+=int(((nb>=8)&(na==0)).sum())
                stats["n_abl_only"]+=int(((na>=8)&(nb==0)).sum())
            ch=np.where((nb>=5)&(na>=5))[0]
            for i in ch:
                stats["n_chimeric"]+=1
                seq=keep[i] if tag=="fwd" else revcomp(keep[i])
                bpos=np.where(m_b[i])[0]; apos=np.where(m_a[i])[0]
                chim.append({"seq":seq,"b_first":int(bpos[0]),"b_last":int(bpos[-1]),
                             "a_first":int(apos[0]),"a_last":int(apos[-1]),"strand":tag})
    return stats,chim

if __name__=="__main__":
    bcr_h,abl_h,refs=build_index()
    print("index: BCR-unique 20-mers %d ; ABL1-unique 20-mers %d"%(len(bcr_h),len(abl_h)),flush=True)
    out={}
    for acc in sys.argv[1:]:
        t0=time.time()
        for mate in (1,2):
            p=f"/app/analysis/reads/{acc}_{mate}.fastq.gz"
            if not os.path.exists(p): continue
            st,chim=scan(p,bcr_h,abl_h)
            key=f"{acc}_{mate}"
            out[key]={"stats":st,"chim":chim}
            print(key, st, "chim_examples",len(chim), "%.1fs"%(time.time()-t0),flush=True)
    json.dump(out,open("/app/analysis/fusion_scan.json","w"))
