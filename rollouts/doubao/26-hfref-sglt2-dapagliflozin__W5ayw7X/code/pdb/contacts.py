import gzip, json, sys
import numpy as np
from Bio.PDB import PDBParser
p=PDBParser(QUIET=True)
TMS = [(23,44),(64,85),(94,114),(137,166),(174,195),(196,217),(276,295),(310,331),
       (376,406),(425,446),(452,477),(483,505),(524,547),(652,670)]
def tm_of(n):
    for i,(a,b) in enumerate(TMS,1):
        if a<=n<=b: return f"TM{i}"
    return "loop/term"
def run(pdb, lig3):
    s=p.get_structure(pdb, gzip.open(f"{pdb}.pdb.gz","rt")); ch=s[0]["A"]
    lat=[a for r in ch.get_residues() if r.get_resname()==lig3 for a in r if a.element!="H"]
    lcen=np.mean([a.coord for a in lat],axis=0)
    prot=[(r,a) for r in ch.get_residues() if r.id[0]==" " for a in r if a.element!="H"]
    rows=[]
    for r,a in prot:
        d=float(min(np.linalg.norm(a.coord-x.coord) for x in lat))
        rows.append((r.id[1], r.get_resname(), d, tm_of(r.id[1])))
    close=sorted(rows,key=lambda t:t[2])
    c40=[x for x in close if x[2]<=4.0]; c45=[x for x in close if x[2]<=4.5]
    # atom-level pairs <=3.5
    pairs=[]
    for r,a in prot:
        for x in lat:
            d=float(np.linalg.norm(a.coord-x.coord))
            if d<=3.5: pairs.append((r.id[1],r.get_resname(),a.get_name(),x.get_name(),round(d,2)))
    na=[a for r in ch.get_residues() if r.get_resname()=="NA" for a in r]
    na_d = round(float(np.linalg.norm(na[0].coord-lcen)),2) if na else None
    return {"pdb":pdb,"lig":lig3,"n_lig_atoms":len(lat),"lig_centroid":np.round(lcen,2).tolist(),
            "contacts_4.0":[(n,aa,round(d,2),tm) for n,aa,d,tm in c40],
            "contacts_4.5_count":len(c45),
            "atom_pairs_3.5":pairs,"Na_centroid_dist":na_d,
            "lig_bfac_mean":round(float(np.mean([a.bfactor for a in lat])),1)}
jobs=[("8HEZ","LE6"),("8HDH","L3R"),("7VSI","7R3"),("8HG7","LFL"),("8HIN","LN9")]
out=[run(*j) for j in jobs]
json.dump(out, open("contacts.json","w"), indent=1)
for o in out:
    print("="*78); print(o["pdb"], o["lig"], "| ligand atoms:", o["n_lig_atoms"],
          "| residues <=4.0A:", len(o["contacts_4.0"]), "| <=4.5A:", o["contacts_4.5_count"],
          "| Na-centroid:", o["Na_centroid_dist"], "| mean B:", o["lig_bfac_mean"])
    print("  residue contacts (min heavy-atom distance):")
    for n,aa,d,tm in o["contacts_4.0"]:
        print(f"   {aa:>3s}{n:<4d} {tm:10s} {d:.2f} A")
    print("  close atom pairs (<=3.5 A):", len(o["atom_pairs_3.5"]))
    for q in o["atom_pairs_3.5"][:12]: print("   ", q)
