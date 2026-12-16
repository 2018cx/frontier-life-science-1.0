import sys, os, json
sys.path.insert(0,'/app/analysis')
from struct_util import *
import numpy as np, pandas as pd
REF="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
KEY={"K271":271,"E286":286,"T315":315,"M318":318,"H361":361,"D363":363,"N368":368,"D381":381,"F382":382,"G383":383,"Y393":393}
Hinge=list(range(315,321)); aC=list(range(281,297)); core=list(range(249,270))+list(range(315,326))
ALOOP=list(range(381,403))

def best_chain(chains,het,lig):
    cands=[]
    for ch,res in chains.items():
        if len(res)<120: continue
        try: m,score=map_to_ref(REF,res)
        except Exception: continue
        cov=sum(1 for p in KEY.values() if p in m)
        # ligand proximity
        ld=np.inf
        if lig:
            la=[a.coord for k,h in het.items() if h["resname"]==lig for a in h["atoms"].values()]
            if la and 318 in m:
                r=res[m[318]]
                if "CA" in r["atoms"]:
                    ld=min(np.linalg.norm(r["atoms"]["CA"].coord-a) for a in la)
        cands.append(((ld<12.0, cov, score),ch,res,m,ld))
    cands.sort(key=lambda x:(x[0][0],x[0][1],x[0][2]),reverse=True)
    return cands[0] if cands else None

def analyse(path,lig=None):
    chains,het,meta=parse_pdb(path)
    b=best_chain(chains,het,lig)
    if b is None: return None
    _,ch,res,m,ld=b
    out={"pdb":os.path.basename(path)[:-4],"chain":ch,"res":meta["res"],"title":meta["title"].strip()[:70],"nres":len(res)}
    R=lambda p: res[m[p]] if p in m else None
    def at(p,names=None):
        r=R(p)
        if r is None: return []
        return [r["atoms"][n] for n in names if n in r["atoms"]] if names else list(r["atoms"].values())
    ca=lambda p: (R(p)["atoms"]["CA"].coord if (R(p) is not None and "CA" in R(p)["atoms"]) else None)
    hc=[ca(p) for p in Hinge if ca(p) is not None]
    H=np.mean(hc,axis=0) if hc else None
    fr=centroid(at(382,["CG","CD1","CD2","CE1","CE2","CZ"]))
    dc=centroid(at(381,["OD1","OD2"]))
    out["F382_ring_hinge"]=round(float(np.linalg.norm(fr-H)),2) if (fr is not None and H is not None) else np.nan
    out["D381_coo_hinge"]=round(float(np.linalg.norm(dc-H)),2) if (dc is not None and H is not None) else np.nan
    out["K271NZ_D381OD"]=round(min_dist(at(271,["NZ"]),at(381,["OD1","OD2"])),2)
    out["F382_ring_T315"]=round(float(np.linalg.norm(fr-centroid(at(315,["CB","OG1","CG2"])))),2) if fr is not None else np.nan
    out["K271NZ_E286OE"]=round(min_dist(at(271,["NZ"]),at(286,["OE1","OE2"])),2)
    for k,p in KEY.items():
        r=R(p); out["id_"+k]=(r["seq"] if r is not None else "-")
    out["id_T315_full"]= (R(315)["resname"]+"%d"%(R(315)["resseq"]) if R(315) is not None else "-")
    out["id_DFG_full"]= (R(381)["resname"]+"%d"%(R(381)["resseq"]) if R(381) is not None else "-")
    # ligand contacts
    if lig:
        ligs=[h for k,h in het.items() if h["resname"]==lig]
        out["n_lig"]=len(ligs)
        if ligs:
            L=ligs[0]["atoms"]; latoms=[a for a in L.values() if a.element!="H"]
            out["lig_heavy"]=len(latoms)
            prot=[a.coord for c2,r2 in chains.items() for r in r2 for a in r["atoms"].values()]
            P=np.array(prot)
            dmin=[float(np.min(np.linalg.norm(P-a.coord,axis=1))) for a in latoms]
            out["lig_buried_4A"]=round(float(np.mean([d<4.0 for d in dmin])),3)
            cont=[]
            for c2,r2 in chains.items():
                for r in r2:
                    for an,a in r["atoms"].items():
                        if a.element in ("N","O"):
                            for ln,la in L.items():
                                if la.element in ("N","O"):
                                    d=np.linalg.norm(a.coord-la.coord)
                                    if d<=3.5: cont.append((round(float(d),2),c2,r["resname"],r["resseq"],an,ln))
            cont.sort(); seen=set(); uniq=[]
            for c in cont:
                k=(c[1],c[2],c[3],c[4])
                if k not in seen: seen.add(k); uniq.append(c)
            out["n_contacts"]=len(uniq)
            out["contacts"]=uniq
    # store coords for superposition
    coords={"core":{p:ca(p) for p in core if ca(p) is not None},
            "aC":{p:ca(p) for p in aC if ca(p) is not None},
            "aloop":{p:ca(p) for p in ALOOP if ca(p) is not None},
            "E286":ca(286),"F382":fr,"D381":dc,"H":H}
    lig_atoms=None
    if lig:
        ligs=[h for k,h in het.items() if h["resname"]==lig]
        if ligs: lig_atoms={n:a.coord for n,a in ligs[0]["atoms"].items() if a.element!="H"}
    return out,coords,lig_atoms

if __name__=="__main__":
    groups={"ABL1_imatinib":["1IEP","2HYY","3K5V","3MS9","3MSS","3PYY","6HD4","6HD6","6NPE","6NPU","6NPV","7N9G"],
            "other_imatinib":["3GVU","1T46","8S16","2OIQ","3OEZ","2PL0","1XBB","3HEC","4BKJ","4R7I","6JOL","4CSV"],
            "ABL1_controls":["2GQG","2HZ4","2FO0","1M52","3CS9","2HZI","2G1T","2G2H","4WA9","3QRI","4ZOG","2V7A","2F4J","4TWP","5HU9","8SSN","5MO4","3UE4","2E2B","3QRK","2HZ0","2HIW","3QRJ","4XEY","2G2F","2G2I","1OPL"]}
    rows=[]; store={}
    for g,lst in groups.items():
        for e in lst:
            p=f"/app/analysis/pdb/{e}.pdb"
            if not os.path.exists(p): continue
            lig="STI" if g!="ABL1_controls" else None
            try: r=analyse(p,lig)
            except Exception as ex:
                print(e,"ERR",repr(ex)[:120]); continue
            if r is None: print(e,"no chain"); continue
            o,co,la=r
            o["group"]=g; rows.append(o); store[e]=(o,co,la)
            print("%-5s %-14s chain %s  F-hinge %6.2f  D-hinge %6.2f  K-D %5.2f  F-T315 %5.2f  K-E %5.2f  ids T=%s DFG=%s %s"%(
                e,g,o["chain"],o["F382_ring_hinge"],o["D381_coo_hinge"],o["K271NZ_D381OD"],o["F382_ring_T315"],o["K271NZ_E286OE"],
                o["id_T315_full"],o["id_DFG_full"], ("lig %s contacts %s"%(o.get("lig_heavy"),o.get("n_contacts"))) if lig else ""))
    pd.DataFrame(rows).to_csv("/app/analysis/struct_metrics.csv",index=False)
    import pickle; pickle.dump(store,open("/app/analysis/struct_store.pkl","wb"))
