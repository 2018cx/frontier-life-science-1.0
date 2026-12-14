import sys, warnings, json
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser

LIGANDS={"7w80":"72Q","5tbm":"79A","5ufp":"86D","6e3u":"HNJ","9i64":"A1I0H"}

def heavy_atoms(res):
    return [a for a in res if a.element != "H"]

def analyze(pid):
    s=MMCIFParser(QUIET=True).get_structure(pid, f"data/{pid}.cif")
    lig_name=LIGANDS[pid]
    model=next(s.get_models())
    ligs=[]
    for ch in model:
        for r in ch.get_residues():
            if r.get_resname()==lig_name:
                ligs.append((ch.id,r))
    out={"pid":pid,"ligand":lig_name,"n_ligand_copies":len(ligs)}
    summaries=[]
    for ch_id,r in ligs:
        la=np.array([a.get_coord() for a in heavy_atoms(r)])
        occ=sorted(set(round(a.get_occupancy(),2) for a in r))
        bfs=[a.get_bfactor() for a in r]
        # contacts over ALL protein chains
        per_res={}
        for ch in model:
            for pr in ch.get_residues():
                if pr.id[0] != " ": continue
                pa=np.array([a.get_coord() for a in heavy_atoms(pr)])
                if not len(pa): continue
                d=np.sqrt(((pa[:,None,:]-la[None,:,:])**2).sum(-1))
                mn=float(d.min())
                if mn <= 5.0:
                    idx=np.unravel_index(d.argmin(),d.shape)
                    per_res.setdefault((ch.id,pr.id[1],pr.get_resname()),[]).append((mn,list(pr)[idx[0]].get_name(),list(r)[idx[1]].get_name()))
        c4=sorted([k for k,v in per_res.items() if min(x[0] for x in v)<=4.0], key=lambda k:(k[0],k[1]))
        c5=sorted(per_res.keys(), key=lambda k:(k[0],k[1]))
        summaries.append({
          "chain":ch_id,"lig_seq":r.id[1],"n_lig_atoms":len(list(r)),"occupancy":occ,
          "b_factor_min_med_max":[round(min(bfs),1),round(float(np.median(bfs)),1),round(max(bfs),1)],
          "contacts_4A":[{"chain":k[0],"auth_seq":k[1],"res":k[2],
                          "min_d":round(min(x[0] for x in per_res[k]),2),
                          "pair":per_res[k][0][1]+"-"+per_res[k][0][2]} for k in c4],
          "contacts_5A":[{"chain":k[0],"auth_seq":k[1],"res":k[2],
                          "min_d":round(min(x[0] for x in per_res[k]),2)} for k in c5],
        })
    out["copies"]=summaries
    return out

if __name__=="__main__":
    res=[analyze(p) for p in (sys.argv[1:] or list(LIGANDS))]
    print(json.dumps(res, indent=1))
