import numpy as np, pandas as pd
from Bio.PDB import PDBParser, NeighborSearch
p = PDBParser(QUIET=True)
ACC = {"OD1","OD2","OE1","OE2","OG","OG1","OH","O","ND2","NE2","NZ","N"}
DON = {"N","ND2","NE2","NE","NH1","NH2","NZ","OG","OG1","OH","SG"}
def role(resn, an, el):
    if el=="C": return None
    if resn=="DGJ":
        if an=="N5": return "donor"
        if an.startswith("O"): return "don+acc"
        return None
    if an in ACC and an in DON: return "don+acc"
    if an in ACC: return "acceptor"
    if an in DON: return "donor"
    return None
def hb(a,b):
    v=[role(a.get_parent().resname,a.name,a.element), role(b.get_parent().resname,b.name,b.element)]
    if None in v: return False
    return ("donor" in v or "don+acc" in v) and ("acceptor" in v or "don+acc" in v)
for pdb, chains in [("4DO5",("A","B")), ("3THD",("A","B"))]:
    s = p.get_structure(pdb, f"data/{pdb}.pdb")
    allrows=[]
    for chid in chains:
        ch=s[0][chid]
        prot=[a for a in ch.get_atoms() if a.get_parent().id[0]==" "]
        ns=NeighborSearch(prot)
        dgj=[r for r in ch.get_residues() if r.resname=="DGJ"][0]
        contacts={}; hbs=[]
        for la in dgj:
            for pa in ns.search(la.coord,4.5,level="A"):
                d=float(np.linalg.norm(la.coord-pa.coord))
                key=(pa.get_parent().id[1],pa.get_parent().resname)
                contacts.setdefault(key,[]).append(d)
                if d<=3.3 and hb(la,pa): hbs.append((la.name,f"{pa.get_parent().resname}{pa.get_parent().id[1]}.{pa.name}",round(d,2)))
        print(f"\n==== {pdb} chain {chid}: DGJ contact residues <=4.5A ====")
        for (rn,rnme),ds in sorted(contacts.items()):
            print(f"  {rnme}{rn}: min {min(ds):.2f} A, n={len(ds)}")
        print("  H-bonds <=3.3A:", sorted(set(hbs)))
