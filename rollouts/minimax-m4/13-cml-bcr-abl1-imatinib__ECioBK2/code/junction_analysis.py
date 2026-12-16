import sys, json, collections
sys.path.insert(0,'/app/analysis')
import verify_fusion as V
import numpy as np
R=V.Ref()
data=json.load(open("/app/analysis/paired_scan2.json"))
def align_exact(read,ref,start_hint=None):
    """best ungapped placement of read in ref; returns (ref_pos, n_mismatch, strand)"""
    best=(None,10**9,"+")
    rcs=V.revcomp(read)
    for strand,s in (("+",read),("-",rcs)):
        for p in range(0,len(ref)-len(s)+1):
            mm=sum(1 for i in range(len(s)) if ref[p+i]!=s[i])
            if mm<best[1]: best=(p,mm,strand)
            if mm==0: return best
    return best
def junction_seq(read,res):
    """given resolve() output for a chimeric read, return the exact split and the junction context"""
    out={}
    for k,v in res.items():
        g1,g2=("BCR","ABL1") if k=="BCR->ABL1" else ("ABL1","BCR")
        ref1=R.bcr if g1=="BCR" else R.abl
        ref2=R.bcr if g2=="BCR" else R.abl
        k1="bcr" if g1=="BCR" else "abl"; k2="bcr" if g2=="BCR" else "abl"
        p1=v[k1+"_ref_pos"]; p2=v[k2+"_ref_pos"]
        r1pos=v[k1+"_read_pos"]; r2pos=v[k2+"_read_pos"]
        s=read if v["orient"]=="fwd" else V.revcomp(read)
        # exact breakpoint: longest prefix of s (from r1pos) matching ref1, longest suffix matching ref2
        # walk forward from the last g1 k-mer
        best_split=None
        for split in range(len(s)+1):
            # prefix s[:split] must match ref1 ending at p1+(r1pos+20-1) ... approximate; do local check
            a_start=p1+ (0) - r1pos   # ref1 position corresponding to read pos 0 (if ungapped)
            b_start=p2 - r2pos
            if a_start<0 or b_start<0: continue
            pre=s[:split]; suf=s[split:]
            if a_start+len(pre)>len(ref1) or b_start+len(suf)>len(ref2): continue
            mm1=sum(1 for i in range(len(pre)) if ref1[a_start+i]!=pre[i])
            mm2=sum(1 for i in range(len(suf)) if ref2[b_start+i]!=suf[i])
            if mm1+mm2==0:
                best_split=(split,a_start+len(pre),b_start)
                break
        out[k]={"split":best_split,"g1":g1,"g2":g2,"p1":p1,"p2":p2}
    return out
summary={}
for name,d in data.items():
    seen=set(); recs=[]
    for kind in ("mixed","discordant"):
        for c in d[kind]:
            key=(c["r1"],c["r2"])
            if key in seen: continue
            seen.add(key)
            e={"kind":kind,"m1":c["m1"],"m2":c["m2"],"r1":c["r1"],"r2":c["r2"],"detail":{}}
            for tag,seq in (("r1",c["r1"]),("r2",c["r2"])):
                r=V.resolve(seq,R)
                if r:
                    e["detail"][tag]={"resolve":r,"junction":junction_seq(seq,r),"seq":seq}
                else:
                    seeds=R.seed(seq) or R.seed(V.revcomp(seq))
                    e["detail"][tag]={"single":sorted(set(g for _,g,_ in seeds)),"seq":seq}
            recs.append(e)
    summary[name]={"n_pairs":d["n_pairs"],"n_unique_candidates":len(recs),"records":recs}
    print("#"*30,name,"pairs",d["n_pairs"],"unique candidate pairs",len(recs))
    for e in recs:
        for tag in ("r1","r2"):
            det=e["detail"][tag]
            if "resolve" in det:
                for k,j in det["junction"].items():
                    sp=j["split"]
                    if sp:
                        split,aend,bstart=sp
                        s=det["seq"] if det["resolve"][k]["orient"]=="fwd" else V.revcomp(det["seq"])
                        left=s[:split]; right=s[split:]
                        print(f"   {tag} {k}: {j['g1']} ends at ref {aend-1} (exon {V.exon_of(R,j['g1'],aend-1)[0]}) | {j['g2']} starts at ref {bstart} (exon {V.exon_of(R,j['g2'],bstart)[0]})")
                        print(f"        left : ...{left[-35:]}")
                        print(f"        right: {right[:35]}...")
json.dump(summary,open("/app/analysis/junction_analysis.json","w"),indent=1)
