import sys, os, json, pickle
sys.path.insert(0,'/app/analysis')
from struct_util import *
import numpy as np, pandas as pd
REF="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
KEY={"K271":271,"E286":286,"T315":315,"M318":318,"H361":361,"D363":363,"N368":368,"D381":381,"F382":382,"G383":383,"Y393":393}
Hinge=list(range(315,321)); aC=list(range(281,297)); core=list(range(249,270))+list(range(315,326)); ALOOP=list(range(381,403))

def analyse_chain(res,m,het,lig):
    R=lambda p: res[m[p]] if p in m else None
    def at(p,names=None):
        r=R(p)
        if r is None: return []
        return [r["atoms"][n] for n in names if n in r["atoms"]] if names else list(r["atoms"].values())
    ca=lambda p: (R(p)["atoms"]["CA"].coord if (R(p) is not None and "CA" in R(p)["atoms"]) else None)
    hc=[ca(p) for p in Hinge if ca(p) is not None]
    H=np.mean(hc,axis=0) if hc else None
    o={}
    fr=centroid(at(382,["CG","CD1","CD2","CE1","CE2","CZ"])); dc=centroid(at(381,["OD1","OD2"]))
    o["F382_ring_hinge"]=float(np.linalg.norm(fr-H)) if (fr is not None and H is not None) else np.nan
    o["D381_coo_hinge"]=float(np.linalg.norm(dc-H)) if (dc is not None and H is not None) else np.nan
    o["K271NZ_D381OD"]=min_dist(at(271,["NZ"]),at(381,["OD1","OD2"]))
    o["F382_ring_T315"]=float(np.linalg.norm(fr-centroid(at(315,["CB","OG1","CG2"])))) if fr is not None else np.nan
    o["K271NZ_E286OE"]=min_dist(at(271,["NZ"]),at(286,["OE1","OE2"]))
    for k,p in KEY.items():
        r=R(p); o["id_"+k]=(r["seq"] if r is not None else "-")
    o["id_T315_full"]=(R(315)["resname"]+"%d"%R(315)["resseq"]) if R(315) is not None else "-"
    o["id_DFG_full"]=(R(381)["resname"]+"%d"%R(381)["resseq"]) if R(381) is not None else "-"
    o["coord_core"]={p:ca(p) for p in core if ca(p) is not None}
    o["coord_aC"]={p:ca(p) for p in aC if ca(p) is not None}
    o["coord_aloop"]={p:ca(p) for p in ALOOP if ca(p) is not None}
    o["E286_CA"]=ca(286); o["F382_ring"]=fr; o["D381_coo"]=dc; o["H"]=H
    # ligand: nearest instance of `lig`
    if lig:
        best=None
        for k,h in het.items():
            if h["resname"]!=lig: continue
            lat=[a for a in h["atoms"].values() if a.element!="H"]
            if not lat: continue
            lc=centroid(lat)
            d=float(np.linalg.norm(lc-H)) if H is not None else np.inf
            if best is None or d<best[0]: best=(d,h,lat)
        if best:
            d,h,lat=best
            o["lig_resname"]=lig; o["lig_id"]=h["resseq"]; o["lig_heavy"]=len(lat)
            o["lig_centroid_hinge"]=d
            prot=[a.coord for a in res for r in res for a in [a] ] if False else np.array([a.coord for r in res for a in r["atoms"].values()])
            dmin=[float(np.min(np.linalg.norm(prot-a.coord,axis=1))) for a in lat]
            o["lig_buried_4A"]=float(np.mean([dd<4.0 for dd in dmin]))
            cont=[]
            for r in res:
                for an,a in r["atoms"].items():
                    if a.element in ("N","O"):
                        for ln,la in h["atoms"].items():
                            if la.element in ("N","O"):
                                dd=float(np.linalg.norm(a.coord-la.coord))
                                if dd<=3.5: cont.append((round(dd,2),r["resname"],r["resseq"],an,ln))
            cont.sort(); seen=set(); uniq=[]
            for c in cont:
                k2=(c[1],c[2],c[3])
                if k2 not in seen: seen.add(k2); uniq.append(c)
            o["n_contacts"]=len(uniq); o["contacts"]=uniq
            o["lig_coords"]={n:a.coord for n,a in h["atoms"].items() if a.element!="H"}
    return o

def analyse(path,lig=None):
    chains,het,meta=parse_pdb(path)
    out=[]
    for ch,res in chains.items():
        if len(res)<150: continue
        try: m,score=map_to_ref(REF,res)
        except Exception: continue
        cov=sum(1 for p in KEY.values() if p in m)
        if cov<8: continue
        o=analyse_chain(res,m,het,lig)
        o.update({"pdb":os.path.basename(path)[:-4],"chain":ch,"res":meta["res"],"title":meta["title"].strip()[:70],
                  "nres":len(res),"map_cov":cov,"align_score":score})
        out.append(o)
    return out

groups={"ABL1_imatinib":["1IEP","2HYY","3K5V","3MS9","3MSS","3PYY","6HD4","6HD6","6NPE","6NPU","6NPV","7N9G"],
        "other_imatinib":["3GVU","1T46","8S16","2OIQ","3OEZ","2PL0","1XBB","3HEC","4BKJ","4R7I","6JOL","4CSV"],
        "ABL1_control":["2GQG","2HZ4","2FO0","1M52","3CS9","2HZI","2G1T","2G2H","4WA9","3QRI","4ZOG","2V7A","2F4J","4TWP","5HU9","8SSN","5MO4","3UE4","2E2B","3QRK","2HZ0","2HIW","3QRJ","4XEY","2G2F","2G2I","1OPL"]}
rows=[]
for g,lst in groups.items():
    for e in lst:
        p=f"/app/analysis/pdb/{e}.pdb"
        if not os.path.exists(p): continue
        try: res=analyse(p,"STI" if g!="ABL1_control" else None)
        except Exception as ex: print(e,"ERR",repr(ex)[:100]); continue
        for o in res:
            o["group"]=g; rows.append(o)
df=pd.DataFrame([{k:v for k,v in o.items() if not isinstance(v,(dict,list))} for o in rows])
df.to_csv("/app/analysis/struct_metrics.csv",index=False)
pickle.dump(rows,open("/app/analysis/struct_rows.pkl","wb"))
print(df.groupby("group")[["F382_ring_hinge","D381_coo_hinge","K271NZ_D381OD","F382_ring_T315","K271NZ_E286OE"]].agg(["count","min","max"]).to_string())
print("\n=== imatinib-bound chains ===")
sub=df[df["group"].isin(["ABL1_imatinib","other_imatinib"])]
print(sub[["pdb","chain","res","group","F382_ring_hinge","D381_coo_hinge","K271NZ_D381OD","K271NZ_E286OE","lig_centroid_hinge","lig_buried_4A","n_contacts","id_T315_full","id_DFG_full"]].to_string(index=False))
