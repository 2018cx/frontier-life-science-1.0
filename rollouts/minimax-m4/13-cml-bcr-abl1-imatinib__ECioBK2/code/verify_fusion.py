"""Verify candidate BCR/ABL1 chimeric reads and resolve the breakpoint."""
import sys, json
sys.path.insert(0,'/app/analysis')
import numpy as np
K=20
MAXMM=3
BASES=np.full(256,4,dtype=np.uint8)
for ch,code in zip(b"ACGTacgt",[0,1,2,3,0,1,2,3]): BASES[ch]=code
def h1(s):
    a=np.frombuffer(s.encode(),dtype=np.uint8); c=BASES[a]
    if (c==4).any(): return None
    h=np.uint64(0)
    for j in range(K): h=(h<<np.uint64(2))|np.uint64(c[j])
    return h
def revcomp(s): return s.translate(str.maketrans("ACGTacgtNn","TGCAtgcaNn"))[::-1]
class Ref:
    def __init__(self):
        bcr=json.load(open("/app/analysis/BCR_cdna.txt"))["seq"]
        bm=json.load(open("/app/analysis/BCR_ensembl_canonical.json"))
        bcr=bcr[:sum(e[1]-e[0]+1 for e in bm["exons"])]
        a1b=json.load(open("/app/analysis/ABL1_1b.json"))
        self.bcr=bcr; self.abl=a1b["cdna"]
        self.ex_bcr=[]; pos=0
        for (s,e,i) in bm["exons"]:
            L=e-s+1; self.ex_bcr.append((pos,pos+L)); pos+=L
        self.ex_abl=[]; pos=0
        for (s,e,i) in a1b["exons"]:
            L=e-s+1; self.ex_abl.append((pos,pos+L)); pos+=L
        self.idx={}
        for name,seq in (("BCR",self.bcr),("ABL1",self.abl)):
            for i in range(len(seq)-K+1):
                hv=h1(seq[i:i+K])
                if hv is None: continue
                self.idx.setdefault(int(hv),[]).append((name,i))
    def seed(self,read):
        """return list of (read_pos, gene, ref_pos)"""
        out=[]
        for p in range(len(read)-K+1):
            hv=h1(read[p:p+K])
            if hv is None: continue
            for g,i in self.idx.get(int(hv),[]): out.append((p,g,i))
        return out
def resolve(read,R):
    """Classify a read as a BCR->ABL1 or ABL1->BCR chimera and locate the junction.
    Uses the LAST k-mer of the 5' gene and the FIRST k-mer of the 3' gene."""
    res={}
    for orient,s in (("fwd",read),("rev",revcomp(read))):
        seeds=R.seed(s)
        if not seeds: continue
        bp=[(p,i) for p,g,i in seeds if g=="BCR"]
        ap=[(p,i) for p,g,i in seeds if g=="ABL1"]
        if not bp or not ap: continue
        b_last=max(bp); a_first=min(ap)
        if b_last[0] < a_first[0]:
            res["BCR->ABL1"]={"orient":orient,"bcr_read_pos":b_last[0],"bcr_ref_pos":b_last[1],
                              "abl_read_pos":a_first[0],"abl_ref_pos":a_first[1],
                              "gap_read":a_first[0]-(b_last[0]+K),
                              "n_bcr_kmers":len(bp),"n_abl_kmers":len(ap)}
        a_last=max(ap); b_first=min(bp)
        if a_last[0] < b_first[0]:
            res["ABL1->BCR"]={"orient":orient,"abl_read_pos":a_last[0],"abl_ref_pos":a_last[1],
                              "bcr_read_pos":b_first[0],"bcr_ref_pos":b_first[1],
                              "gap_read":b_first[0]-(a_last[0]+K),
                              "n_bcr_kmers":len(bp),"n_abl_kmers":len(ap)}
    return res

def exact_breakpoint(read,R,info,kind):
    """Return (split_in_oriented_read, ref_end_of_5prime, ref_start_of_3prime) or None."""
    s=read if info["orient"]=="fwd" else revcomp(read)
    if kind=="BCR->ABL1":
        g1,g2,k1,k2,ref1,ref2="BCR","ABL1","bcr","abl",R.bcr,R.abl
    else:
        g1,g2,k1,k2,ref1,ref2="ABL1","BCR","abl","bcr",R.abl,R.bcr
    off1=info[k1+"_ref_pos"]-info[k1+"_read_pos"]
    off2=info[k2+"_ref_pos"]-info[k2+"_read_pos"]
    lo=info[k1+"_read_pos"]+K-1; hi=info[k2+"_read_pos"]+1
    cands=[]
    for split in range(max(1,lo-25),min(len(s),hi+25)+1):
        pre=s[:split]; suf=s[split:]
        if off1<0 or off2+split<0 or off1+len(pre)>len(ref1) or off2+split+len(suf)>len(ref2): continue
        mm1=sum(1 for i in range(len(pre)) if ref1[off1+i]!=pre[i])
        mm2=sum(1 for i in range(len(suf)) if ref2[off2+split+i]!=suf[i])
        # require an exact match in the 20 nt immediately flanking the junction on both sides
        fl1=sum(1 for i in range(max(0,len(pre)-20),len(pre)) if ref1[off1+i]!=pre[i])
        fl2=sum(1 for i in range(0,min(20,len(suf))) if ref2[off2+split+i]!=suf[i])
        if mm1+mm2<=MAXMM and fl1==0 and fl2==0:
            cands.append((split,off1+len(pre),off2+split,mm1+mm2))
    if not cands: return None
    cands.sort(key=lambda t:(t[3],-t[0]))
    return cands[0] if len(cands)==1 else cands

def exon_of(R,which,pos):
    ex=R.ex_bcr if which=="BCR" else R.ex_abl
    for k,(a,b) in enumerate(ex):
        if a<=pos<b: return k+1,(pos-a),(b-1-pos)
    return None,None,None
if __name__=="__main__":
    R=Ref()
    print("refs loaded: BCR",len(R.bcr),"ABL1",len(R.abl),"kmer index",len(R.idx))
    data=json.load(open("/app/analysis/paired_scan.json"))
    out={}
    for name,d in data.items():
        recs=[]
        for f in d["fusion"]:
            entry={"r1":f["r1"],"r2":f["r2"],"m1":f["m1"],"m2":f["m2"]}
            for tag,seq in (("r1",f["r1"]),("r2",f["r2"])):
                r=resolve(seq,R)
                if r: entry[tag+"_resolve"]=r
                else:
                    # single-gene read: report gene and coordinate
                    seeds=R.seed(seq) or R.seed(revcomp(seq))
                    if seeds:
                        g=seeds[0][1]; pos=seeds[0][2]
                        entry[tag+"_single"]={"gene":g,"ref_pos":pos,"n_seeds":len(seeds),
                                               "exon":exon_of(R,g,pos)[0]}
                    else: entry[tag+"_single"]=None
            recs.append(entry)
        out[name]=recs
        print(name,"candidate pairs:",len(recs))
        for e in recs[:4]:
            print("   ",{k:v for k,v in e.items() if k not in ("r1","r2")})
    json.dump(out,open("/app/analysis/fusion_verified.json","w"),indent=1)
