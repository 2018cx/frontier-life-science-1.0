import sys, os, pickle, numpy as np, pandas as pd
sys.path.insert(0,'/app/analysis')
from struct_util import *
REF="".join(l.strip() for l in open("/app/analysis/ABL1_P00519.fasta") if not l.startswith(">"))
KEY={"K271":271,"E286":286,"T315":315,"M318":318,"D381":381,"F382":382}
Hinge=list(range(315,321))
ADDITIVES={"SO4","GOL","PO4","EDO","PEG","DMS","MES","ACT","CL","NA","MG","2PE","P6G","PGE","BME","DTT","TRS","EPE","CIT","FMT","NO3","IOD","BR","CA","ZN","MN","K","HOH","DMS","BOG","LDA","OLC","PLM","MYR","ATP","ADP","ANP","AGS","AMP"}
def analyse(path):
    chains,het,meta=parse_pdb(path)
    rows=[]
    for ch,res in chains.items():
        if len(res)<150: continue
        try: m,score=map_to_ref(REF,res)
        except Exception: continue
        if sum(1 for p in KEY.values() if p in m)<5: continue
        R=lambda p: res[m[p]] if p in m else None
        ca=lambda p:(R(p)["atoms"]["CA"].coord if (R(p) is not None and "CA" in R(p)["atoms"]) else None)
        hc=[ca(p) for p in Hinge if ca(p) is not None]
        H=np.mean(hc,axis=0)
        def at(p,names): 
            r=R(p); return [r["atoms"][n] for n in names if r is not None and n in r["atoms"]]
        phe=at(382,["CG","CD1","CD2","CE1","CE2","CZ"]); asp=at(381,["OD1","OD2"])
        if not phe or not asp: continue
        # find ATP-site ligand
        cand=[]
        for k,h in het.items():
            if h["resname"] in ADDITIVES: continue
            lat=[a for a in h["atoms"].values() if a.element!="H"]
            if len(lat)<12: continue
            lc=centroid(lat); d=float(np.linalg.norm(lc-H))
            if d<12: cand.append((d,h,lat))
        if not cand: 
            rows.append({"pdb":os.path.basename(path)[:-4],"chain":ch,"lig":"none"}); continue
        cand.sort(); d,h,lat=cand[0]
        d_phe=min_dist(phe,lat); d_asp=min_dist(asp,lat)
        rows.append({"pdb":os.path.basename(path)[:-4],"chain":ch,"res":meta["res"],"lig":h["resname"],
                     "lig_n_heavy":len(lat),"lig_centroid_hinge":round(d,2),
                     "d_Phe_lig":round(d_phe,2),"d_Asp_lig":round(d_asp,2),
                     "F382_ring_hinge":round(float(np.linalg.norm(centroid(phe)-H)),2),
                     "D381_coo_hinge":round(float(np.linalg.norm(centroid(asp)-H)),2),
                     "K271NZ_E286OE":round(min_dist(at(271,["NZ"]),at(286,["OE1","OE2"])),2),
                     "gatekeeper":(R(315)["resname"]+"%d"%R(315)["resseq"]) if R(315) is not None else "-"})
    return rows
all_rows=[]
groups={"ABL1_imatinib":["1IEP","2HYY","3K5V","3MS9","3MSS","3PYY","6HD4","6HD6","6NPE","6NPU","6NPV","7N9G"],
        "other_imatinib":["3GVU","1T46","8S16","2OIQ","3OEZ","2PL0","1XBB","3HEC","4BKJ","4R7I","6JOL","4CSV"],
        "ABL1_control":["2GQG","2HZ4","2FO0","1M52","3CS9","2HZI","2G1T","2G2H","4WA9","3QRI","4ZOG","2V7A","2F4J","4TWP","5HU9","8SSN","5MO4","3UE4","2E2B","3QRK","2HZ0","2HIW","3QRJ","4XEY","2G2F","2G2I","1OPL"]}
for g,lst in groups.items():
    for e in lst:
        p=f"/app/analysis/pdb/{e}.pdb"
        if not os.path.exists(p): continue
        for r in analyse(p):
            r["group"]=g; all_rows.append(r)
df=pd.DataFrame(all_rows)
df.to_csv("/app/analysis/ligand_dfg.csv",index=False)
pd.set_option("display.width",220)
print(df.to_string(index=False))
