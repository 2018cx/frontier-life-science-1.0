from Bio.PDB import FastMMCIFParser, Vector
import warnings, json, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
h2b={int(k):v for k,v in json.load(open("/app/data/uniprot/human2bovine.json")).items()}
b2h={v:k for k,v in h2b.items()}
HEAVY=lambda a: a.element!="H"
def centroid(atoms):
    return np.mean([a.get_coord() for a in atoms],axis=0)
def analyze(pdb, chain, lig_code, numbering):
    s=FastMMCIFParser(QUIET=True).get_structure(pdb,f"/app/data/rcsb/{pdb}.cif")
    model=next(s.get_models()); ch=model[chain]
    prot=[r for r in ch.get_residues() if r.id[0]==" "]
    lig=[r for r in ch.get_residues() if r.resname==lig_code]
    assert lig, "no ligand"
    latoms=[a for a in lig[0].get_atoms() if HEAVY(a)]
    adp=[r for r in ch.get_residues() if r.resname in ("ADP",)]
    contacts={}
    for r in prot:
        ds=[]
        for pa in r.get_atoms():
            if not HEAVY(pa): continue
            for la in latoms:
                d=np.linalg.norm(pa.get_coord()-la.get_coord())
                if d<=4.5: ds.append((round(float(d),2),pa.element,la.element,pa.get_name()))
        if ds:
            mn=min(ds)
            contacts[r.id[1]]={"min":mn[0],"pairs":sorted(ds)[:4]}
    # H-bond candidates: protein N/O to ligand N/O <=3.5 A
    hb=[]
    for r in prot:
        for pa in r.get_atoms():
            if pa.element not in ("N","O"): continue
            for la in latoms:
                if la.element not in ("N","O"): continue
                d=np.linalg.norm(pa.get_coord()-la.get_coord())
                if d<=3.5: hb.append((r.id[1],r.resname,pa.get_name(),la.get_name(),round(float(d),2)))
    lc=centroid(latoms); ac=centroid([a for a in adp[0].get_atoms() if HEAVY(a)]) if adp else None
    # distances to functional regions (human numbering mapped where needed)
    def resdist(reslist):
        ats=[a for r in prot if r.id[1] in reslist for a in r.get_atoms() if HEAVY(a)]
        return round(float(np.linalg.norm(lc-centroid(ats))),1) if ats else None
    ploop_b=[h2b[h] for h in range(178,186)]            # P-loop / nucleotide binding
    conv_b =sorted(set(h2b[h] for h in range(720,776))) # converter
    relay_b=sorted(set(h2b[h] for h in range(485,515))) # relay helix/lp region
    actin_b=sorted(set(h2b[h] for h in list(range(655,678))+list(range(757,772))))
    out={"pdb":pdb,"chain":chain,"n_lig_heavy":len(latoms),
         "lig_centroid_to_ADP":round(float(np.linalg.norm(lc-ac)),1) if ac is not None else None,
         "to_Ploop":resdist(ploop_b),"to_converter":resdist(conv_b),
         "to_relay":resdist(relay_b),"to_actin_loop":resdist(actin_b),
         "fraction_lig_atoms_contacting":round(np.mean([any(np.linalg.norm(a.get_coord()-pa.get_coord())<=4.0 for r in prot for pa in r.get_atoms() if HEAVY(pa)) for a in latoms]),3),
         "contacts":contacts,"hbonds":hb}
    return out, prot, latoms
res8,_,_=analyze("8QYR","B","XB2","bovine")
res9,_,_=analyze("9GZ2","A","XB2","human")
def show(r, mapping):
    print("="*90); print(r["pdb"],"XB2 contacts (residue shown as HUMAN MYH7 numbering)")
    print(f"lig heavy atoms={r['n_lig_heavy']} frac contacting protein(<=4A)={r['fraction_lig_atoms_contacting']}")
    print(f"centroid distances(A): to ADP={r['lig_centroid_to_ADP']} P-loop={r['to_Ploop']} converter={r['to_converter']} relay={r['to_relay']} actin-loop={r['to_actin_loop']}")
    rows=[]
    for bnum,info in sorted(r["contacts"].items(), key=lambda kv: kv[1]["min"]):
        hum = bnum if mapping=="human" else b2h.get(bnum)
        rows.append((hum,bnum,info["min"]))
    for hum,bnum,d in rows: print(f"  human {hum:>4} (auth {bnum:>4})  min d={d}")
    print("H-bond candidates N/O<=3.5A:")
    for h in r["hbonds"]:
        bnum=h[0]; hum=bnum if mapping=="human" else b2h.get(bnum)
        print(f"  human {hum:>4} {h[1]} {h[2]} -- {h[3]} d={h[4]}")
    return set((b if mapping=="human" else b2h.get(b)) for b in r["contacts"])
p1=show(res8,"bovine"); p2=show(res9,"human")
print("="*90)
print("pocket overlap (human-numbered contact residues):",sorted(p1&p2))
print("8QYR-only:",sorted(p1-p2)); print("9GZ2-only:",sorted(p2-p1))
print(f"Jaccard={len(p1&p2)/len(p1|p2):.2f} | shared={len(p1&p2)} union={len(p1|p2)}")
json.dump({"8QYR":res8,"9GZ2":res9},open("/app/data/rcsb/contacts.json","w"),indent=1)
