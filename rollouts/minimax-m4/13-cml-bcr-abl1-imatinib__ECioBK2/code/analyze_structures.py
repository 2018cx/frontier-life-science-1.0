import sys, os, json, math
sys.path.insert(0,'/app/analysis')
from struct_util import *
import numpy as np, pandas as pd

REF="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
KEY={"K271":271,"E286":286,"T315":315,"M318":318,"H361":361,"D363":363,"N368":368,"D381":381,"F382":382,"G383":383,"Y393":393}
Hinge=list(range(315,321))          # T315 E316 F317 M318 T319 Y320
aC=list(range(281,297))             # alphaC helix
core=list(range(249,270))+list(range(315,326))   # beta1-3 + hinge, for superposition

def analyse(path, want_lig=None):
    chains,het,meta=parse_pdb(path)
    best=None
    for ch,res in chains.items():
        if len(res)<120: continue
        try:
            m,score=map_to_ref(REF,res)
        except Exception as e:
            continue
        cov=sum(1 for p in KEY.values() if p in m)
        if best is None or (cov,score)>best[0]:
            best=((cov,score),ch,res,m)
    if best is None: return None
    (cov,score),ch,res,m=best
    out={"file":os.path.basename(path),"chain":ch,"res":meta["res"],"title":meta["title"].strip()[:80],
         "nres":len(res),"map_cov":cov,"align_score":round(score,1)}
    def R(p):
        if p not in m: return None
        return res[m[p]]
    def atoms(p,names=None):
        r=R(p)
        if r is None: return []
        if names is None: return list(r["atoms"].values())
        return [r["atoms"][n] for n in names if n in r["atoms"]]
    def ca(p):
        r=R(p)
        return r["atoms"]["CA"].coord if (r is not None and "CA" in r["atoms"]) else None
    # hinge centroid
    hc=[ca(p) for p in Hinge if ca(p) is not None]
    H=np.mean(hc,axis=0) if hc else None
    out["hinge_n"]=len(hc)
    fr=centroid(atoms(382,["CG","CD1","CD2","CE1","CE2","CZ"]))
    dc=centroid(atoms(381,["OD1","OD2"]))
    out["F382_ring_to_hinge"]=round(float(np.linalg.norm(fr-H)),2) if (fr is not None and H is not None) else np.nan
    out["D381_coo_to_hinge"]=round(float(np.linalg.norm(dc-H)),2) if (dc is not None and H is not None) else np.nan
    out["K271NZ_D381OD"]=round(min_dist(atoms(271,["NZ"]),atoms(381,["OD1","OD2"])),2)
    out["F382_ring_to_T315"]=round(float(np.linalg.norm(fr-centroid(atoms(315,["CB","OG1","CG2"])))),2) if fr is not None else np.nan
    out["K271NZ_E286OE"]=round(min_dist(atoms(271,["NZ"]),atoms(286,["OE1","OE2"])),2)
    # residue identities at key positions
    for k,p in KEY.items():
        r=R(p); out["id_"+k]=r["seq"] if r is not None else "-"
    # ligand
    if want_lig:
        ligs=[h for k,h in het.items() if h["resname"]==want_lig]
        out["n_lig"]=len(ligs)
        if ligs:
            L=ligs[0]["atoms"]; latoms=list(L.values())
            lc=centroid(latoms)
            # distance from ligand to hinge centroid
            out["lig_to_hinge"]=round(float(np.linalg.norm(lc-H)),2) if H is not None else np.nan
            # contacts: protein polar atoms within 3.5 A of ligand N/O
            cont=[]
            for ch2,res2 in chains.items():
                for r2 in res2:
                    for an,a in r2["atoms"].items():
                        if a.element in ("N","O","S"):
                            for ln,la in L.items():
                                if la.element in ("N","O"):
                                    d=np.linalg.norm(a.coord-la.coord)
                                    if d<=3.5:
                                        cont.append((round(float(d),2),ch2,r2["resname"],r2["resseq"],an,ln))
            cont.sort()
            seen=set(); uniq=[]
            for c in cont:
                k=(c[1],c[2],c[3],c[4])
                if k in seen: continue
                seen.add(k); uniq.append(c)
            out["contacts"]=uniq[:12]
            out["n_contacts_3p5"]=len(uniq)
            # heavy atom count and buried fraction
            heavy=[a for a in latoms if a.element!="H"]
            out["lig_heavy"]=len(heavy)
            # nearest protein atom distance for each ligand atom
            prot=[a.coord for ch2,res2 in chains.items() for r2 in res2 for a in r2["atoms"].values()]
            P=np.array(prot)
            dmin=[float(np.min(np.linalg.norm(P-a.coord,axis=1))) for a in heavy]
            out["lig_buried_frac_4A"]=round(float(np.mean([d<4.0 for d in dmin])),3)
            out["lig_max_dist"]=round(max(dmin),2)
    return out,chains,het,meta,m,res,ch

if __name__=="__main__":
    rows=[]
    for e in ["1IEP","2HYY","3K5V","3MS9","3MSS","3PYY","6HD4","6HD6","6NPE","6NPU","6NPV","7N9G"]:
        p=f"/app/analysis/pdb/{e}.pdb"
        if not os.path.exists(p): continue
        r=analyse(p,"STI")
        if r is None: print(e,"no chain"); continue
        o=r[0]; rows.append(o)
        print(e, o["chain"], o["res"], "cov",o["map_cov"], "F->hinge",o["F382_ring_to_hinge"], "D->hinge",o["D381_coo_to_hinge"],
              "K-D",o["K271NZ_D381OD"], "F-T315",o["F382_ring_to_T315"], "K-E",o["K271NZ_E286OE"], "lig->hinge",o.get("lig_to_hinge"),
              "contacts",o.get("n_contacts_3p5"), "buried",o.get("lig_buried_frac_4A"))
        print("    ids:", {k:o["id_"+k] for k in ["K271","E286","T315","M318","D381","F382"]})
        for c in o.get("contacts",[])[:8]: print("      contact",c)
