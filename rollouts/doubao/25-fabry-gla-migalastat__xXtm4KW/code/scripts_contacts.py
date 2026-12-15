import json, numpy as np, pandas as pd
from Bio.PDB import PDBParser, NeighborSearch, vectors
p = PDBParser(QUIET=True)

ACCEPTOR = {"OD1","OD2","OE1","OE2","OG","OG1","OH","O","ND2","NE2","NZ","N"}
DONOR    = {"N","ND2","NE2","NE","NH1","NH2","NZ","OG","OG1","OH","SG"}
# ligand DGJ: N is (protonated) donor; O's donor+acceptor
def atom_role(resname, aname, element=None):
    if element == "C":
        return None
    if resname=="DGJ":
        if aname == "N5": return "donor"
        if aname.startswith("O"): return "don+acc"
        return None
    if aname in ACCEPTOR and aname in DONOR: return "don+acc"
    if aname in ACCEPTOR: return "acceptor"
    if aname in DONOR: return "donor"
    return None

def hbond_ok(r1, r2):
    a1, a2 = r1, r2
    # require donor-acceptor pairing
    roles = [atom_role(a1.get_parent().resname, a1.name, a1.element), atom_role(a2.get_parent().resname, a2.name, a2.element)]
    vals = roles
    if None in vals: return False
    don = "donor" in vals or "don+acc" in vals
    acc = "acceptor" in vals or "don+acc" in vals
    return bool(don and acc)

rows, hbonds, salt = [], [], []
for pdb in ["3S5Y","3TV8"]:
    s = p.get_structure(pdb, f"data/{pdb}.pdb")
    model = s[0]
    prot_atoms = [a for a in model.get_atoms() if a.get_parent().id[0]==" "]
    ns = NeighborSearch(prot_atoms)
    for res in model.get_residues():
        if res.resname!="DGJ": continue
        chain = res.get_parent().id
        lig_atoms = list(res.get_atoms())
        contacts = {}
        for la in lig_atoms:
            for pa in ns.search(la.coord, 4.5, level="A"):
                d = float(np.linalg.norm(la.coord-pa.coord))
                key = (pa.get_parent().id[1], pa.get_parent().resname, chain)
                contacts.setdefault(key, []).append((d, la.name, pa.name, la, pa))
        for (rn, rnme, ch), hits in sorted(contacts.items()):
            mind = min(h[0] for h in hits)
            rows.append(dict(pdb=pdb, chain=ch, resseq=rn, resname=rnme,
                             min_dist=round(mind,2), n_45=len(hits),
                             n_40=sum(1 for h in hits if h[0]<=4.0),
                             pairs=";".join(f"{h[1]}-{h[2]}:{h[0]:.2f}" for h in sorted(hits,key=lambda x:x[0])[:4])))
        # hydrogen bonds (heavy-atom <=3.3A conservative, 3.5 relaxed) and salt bridges
        for la in lig_atoms:
            for pa in ns.search(la.coord, 3.5, level="A"):
                d = float(np.linalg.norm(la.coord-pa.coord))
                if hbond_ok(la, pa):
                    hbonds.append(dict(pdb=pdb, chain=chain, lig=la.name,
                        prot=f"{pa.get_parent().resname}{pa.get_parent().id[1]}.{pa.name}",
                        dist=round(d,2), cutoff="3.5"))
            for pa in ns.search(la.coord, 3.3, level="A"):
                d = float(np.linalg.norm(la.coord-pa.coord))
                if hbond_ok(la, pa):
                    hbonds.append(dict(pdb=pdb, chain=chain, lig=la.name,
                        prot=f"{pa.get_parent().resname}{pa.get_parent().id[1]}.{pa.name}",
                        dist=round(d,2), cutoff="3.3"))
        # salt bridge: DGJ N to Asp/Glu O
        n_atom = [a for a in lig_atoms if a.name=="N5"][0]
        for pa in ns.search(n_atom.coord, 4.0, level="A"):
            if pa.get_parent().resname in ("ASP","GLU") and pa.name in ("OD1","OD2","OE1","OE2"):
                d = float(np.linalg.norm(n_atom.coord-pa.coord))
                salt.append(dict(pdb=pdb, chain=chain,
                    prot=f"{pa.get_parent().resname}{pa.get_parent().id[1]}.{pa.name}", N_dist=round(d,2)))

df = pd.DataFrame(rows)
df.to_csv("results/dgj_contacts.csv", index=False)
hb = pd.DataFrame(hbonds).drop_duplicates()
hb.to_csv("results/dgj_hbonds.csv", index=False)
sb = pd.DataFrame(salt).drop_duplicates()
sb.to_csv("results/dgj_saltbridges.csv", index=False)

print("=== Contact residues (<=4.5 A) per structure/chain ===")
for (pdb,ch), g in df.groupby(["pdb","chain"]):
    print(f"\n{pdb} chain {ch}: {len(g)} residues, <=4.0A: {(g.n_40>0).sum()}")
    print(g[["resseq","resname","min_dist","n_40"]].to_string(index=False))
print("\n=== Putative H-bonds <=3.3 A ===")
print(hb[hb.cutoff=="3.3"].to_string(index=False))
print("\n=== DGJ N salt bridges to Asp/Glu <=4.0 A ===")
print(sb.to_string(index=False))
