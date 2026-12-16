import sys; sys.path.insert(0,'.')
from struct_tools import *
import numpy as np, json, itertools
from Bio.SVDSuperimposer import SVDSuperimposer

TM2 = json.load(open("/app/analysis/data/P31639_TM.json"))
TM1 = json.load(open("/app/analysis/data/P13866_TM.json"))
SGLT2 = ["7VSI","7YNJ","7YNK","8HB0","8HDH","8HEZ","8HG7","8HIN","9KKQ","9KKW","9KL0","9KMN"]
SGLT1 = ["7SL8","7SLA","7WMV","7YNI"]

def ca_by_res(struct, chain="A"):
    d={}
    for r in struct[0][chain].get_residues():
        if r.id[0]!=" ": continue
        if "CA" in r: d[r.id[1]] = np.array(r["CA"].coord, dtype=float)
    return d

def tm_residues(tm, struct_ca):
    out={}
    for i,(a,b,_) in enumerate(tm,1):
        out[i]=[p for p in range(a,b+1) if p in struct_ca]
    return out

def superpose_on(ref_ca, mov_ca, residues):
    R=np.array([ref_ca[p] for p in residues]); M=np.array([mov_ca[p] for p in residues])
    s=SVDSuperimposer(); s.set(R,M); s.run()
    return s.get_rotran(), s.get_rms()

def apply(rot,tran,coord): return np.dot(coord, rot)+tran

def main():
    structs={p:load(p) for p in SGLT2+SGLT1}
    ca={p:ca_by_res(structs[p]) for p in structs}
    tm={p:tm_residues(TM2 if p in SGLT2 else TM1, ca[p]) for p in structs}
    ref="8HEZ"
    allres = sorted(set(itertools.chain(*tm[ref].values())))
    # step 1: superpose on all TM Ca
    transformed={}
    for p in structs:
        common=[r for r in allres if r in ca[p] and r in ca[ref]]
        (rot,tran),rms = superpose_on(ca[ref], ca[p], common)
        transformed[p]={r:apply(rot,tran,ca[p][r]) for r in common}
    # step 2: per-residue variability
    var={}
    for r in allres:
        pts=[transformed[p][r] for p in SGLT2 if r in transformed[p]]
        if len(pts)<8: continue
        var[r]=float(np.sqrt(np.mean(np.sum((np.array(pts)-np.mean(pts,axis=0))**2,axis=1))))
    thr=np.median(list(var.values()))
    core=sorted([r for r,v in var.items() if v<=thr])
    print(f"core residues (low-variance half of TM): {len(core)} of {len(var)}")
    # step 3: re-superpose on core
    transformed2={}
    for p in structs:
        common=[r for r in core if r in ca[p]]
        (rot,tran),rms = superpose_on(ca[ref], ca[p], common)
        transformed2[p]={r:apply(rot,tran,ca[p][r]) for r in ca[p] if r in transformed[p]}
        transformed2[p]["_rms"]=rms
    # per-TM centre displacement relative to 8HEZ
    res={}
    for p in structs:
        d={}
        for i in range(1,15):
            rs=[r for r in tm[p][i] if r in transformed2[p] and r in transformed2[ref]]
            if not rs: continue
            c=np.mean([transformed2[p][r] for r in rs],axis=0)-np.mean([transformed2[ref][r] for r in rs],axis=0)
            d[i]=float(np.linalg.norm(c))
        res[p]=dict(tm_shift=d, core_rms=transformed2[p]["_rms"])
    print("\nPer-TM centre-of-mass displacement (A) relative to 8HEZ after superposing on the rigid core:")
    print("pdb   coreRMS  " + " ".join([f"TM{i:<2d}" for i in range(1,15)]))
    for p in structs:
        print(f"{p}  {res[p]['core_rms']:.2f}    " + " ".join([f"{res[p]['tm_shift'].get(i,float('nan')):4.1f}" for i in range(1,15)]))
    json.dump({"core":core,"results":res}, open("/app/analysis/out/state_analysis.json","w"), indent=1)
    return structs, ca, transformed2, core

if __name__=="__main__":
    main()
