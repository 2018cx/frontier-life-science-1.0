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
# --- locate the kinase domain in the ABL1 1b cDNA
abl=json.load(open("/app/analysis/ABL1_1b.json"))["cdna"]
ref="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
kd_prot=ref[228:512]          # ABL1 residues 229-512
found=None
for fr in range(3):
    p=str(Seq(abl[fr:len(abl)-((len(abl)-fr)%3)]).translate())
    j=p.find(kd_prot[:30])
    if j>=0:
        start=fr+j*3; found=(fr,j,start); break
assert found, "kinase domain not found"
fr,j,start=found
kd_cdna=abl[start:start+len(kd_prot)*3]
print("kinase domain: cDNA %d-%d (%d nt), protein residues %d-%d"%(start,start+len(kd_cdna)-1,len(kd_cdna),229,229+len(kd_prot)-1))
assert str(Seq(kd_cdna).translate())==kd_prot
json.dump({"start":start,"kd_cdna":kd_cdna},open("/app/analysis/abl1_kinase_cdna.json","w"))
kdset=np.unique(hashes([kd_cdna[i:i+K] for i in range(len(kd_cdna)-K+1)],1).ravel())
print("kinase-domain 20-mers:",len(kdset))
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
def pileup(paths,step=10):
    depth=np.zeros(len(kd_cdna),dtype=np.int64)
    mm=collections.defaultdict(lambda: collections.Counter())
    nreads=0; ncand=0
    for p in paths:
        for batch in iter_fastq(p):
            L=len(batch[0]); keep=[r for r in batch if len(r)==L]
            if not keep: continue
            nreads+=len(keep)
            H=hashes(keep,step); Hr=hashes([revcomp(r) for r in keep],step)
            hit=np.maximum(np.isin(H,kdset).sum(1),np.isin(Hr,kdset).sum(1))
            for i in np.where(hit>=1)[0]:
                ncand+=1
                for strand,s in (("+",keep[i]),("-",revcomp(keep[i]))):
                    hh=hashes([s],1)[0]
                    pos=np.where(np.isin(hh,kdset))[0]
                    if len(pos)<5: continue
                    off=int(np.bincount(pos).argmax())   # read pos 0 -> ref pos off (approx)
                    # refine: majority offset from k-mer positions
                    offs=collections.Counter(pos)
                    best=offs.most_common(1)[0][0]
                    if best>=len(kd_cdna): continue
                    for rpos in range(len(s)):
                        rp=best+rpos
                        if rp>=len(kd_cdna): break
                        depth[rp]+=1
                        if s[rpos]!=kd_cdna[rp]:
                            mm[rp][s[rpos]]+=1
    return nreads,ncand,depth,mm
if __name__=="__main__":
    import sys
    paths=sys.argv[1:]
    nreads,ncand,depth,mm=pileup(paths)
    print("reads scanned:",nreads,"candidate reads:",ncand)
    print("median depth over kinase domain: %.1f ; min %d ; max %d"%(np.median(depth),depth.min(),depth.max()))
    # variant calls: position with >=20% alt and depth>=8
    calls=[]
    for rp,cnt in sorted(mm.items()):
        if depth[rp]>=8:
            for alt,c in cnt.items():
                if c/depth[rp]>=0.2: calls.append((rp,kd_cdna[rp],alt,c,int(depth[rp]),round(c/depth[rp],2)))
    print("variant calls (>=20% alt, depth>=8):",len(calls))
    for c in calls[:40]:
        rp,refb,alt,cnt,d,af=c
        prot_pos=229+rp//3
        print("   cDNA %d (protein %d): %s>%s  %d/%d = %.2f"%(rp,prot_pos,refb,alt,cnt,d,af))
    # T315 codon
    t315_cdna=(315-229)*3
    print("\nT315 codon (protein 315) cDNA %d-%d ref=%s depth=%s"%(t315_cdna,t315_cdna+2,kd_cdna[t315_cdna:t315_cdna+3],depth[t315_cdna:t315_cdna+3].tolist()))
    print("mismatches at T315 codon:",{k:dict(v) for k,v in mm.items() if t315_cdna<=k<t315_cdna+3})
    np.save("/app/analysis/kd_depth_%s.npy"%paths[0].split("/")[-1].split("_")[0],depth)
