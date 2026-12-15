import numpy as np
from Bio.PDB import PDBParser, Superimposer
p = PDBParser(QUIET=True)
def chain(pdb, ch="A"): return p.get_structure(pdb, f"data/{pdb}.pdb")[0][ch]
def align(mob, tgt):
    cm = {r.id[1]:r["CA"] for r in mob if r.id[0]==" " and "CA" in r}
    ct = {r.id[1]:r["CA"] for r in tgt if r.id[0]==" " and "CA" in r}
    common = sorted(set(cm)&set(ct))
    sup = Superimposer(); sup.set_atoms([ct[k] for k in common],[cm[k] for k in common]); sup.apply([mob])
def lig(ch, name, seq=None):
    rs=[r for r in ch.get_residues() if r.resname==name and (seq is None or r.id[1]==seq)]
    return rs[0]
def coords(res): return {a.name:a.coord for a in res if a.element!="H"}
def sym_rms(c1, c2):
    v1, v2 = np.array(list(c1.values())), np.array(list(c2.values()))
    d1 = np.sqrt(((v1[:,None,:]-v2[None,:,:])**2).sum(-1))
    nn1 = d1.min(1); nn2 = d1.min(0)
    rms = np.sqrt((np.r_[nn1,nn2]**2).mean())
    return rms, nn1, nn2

# DGJ in 3S5Y(A) vs alpha-galactose GLA in 3HG5(A)
m, t = chain("3HG5"), chain("3S5Y")
align(m, t)
dgj = coords(lig(t,"DGJ")); gal = coords(lig(m,"GLA"))
rms, nn1, nn2 = sym_rms(dgj, gal)
print("3HG5 alpha-D-galactose vs 3S5Y DGJ: symmetric nearest-atom RMSD =", round(rms,2),"A")
print("  per DGJ atom nearest galactose dist:", {k:round(float(v),2) for k,v in zip(dgj.keys(), nn1)})
# ring center distance
ring_d = np.array([v for k,v in dgj.items() if k in ("C1","C2","C3","C4","C5","N5")]).mean(0)
ring_g = np.array([v for k,v in gal.items() if k.startswith("C") and len(k)==2]).mean(0)
print("  ring-center separation:", round(float(np.linalg.norm(ring_d-ring_g)),2),"A")

# also beta-galactose GAL in 3HG5 chain B
mB, tB = chain("3HG5","B"), chain("3S5Y","B")
align(mB, tB)
galB = coords(lig(mB,"GAL"))
dgjB = coords(lig(tB,"DGJ"))
rmsB, _, _ = sym_rms(dgjB, galB)
print("3HG5(B) beta-D-galactose GAL vs DGJ: symmetric RMSD =", round(rmsB,2),"A")

# DGJ pose replicate check already 0.24 A; add: distance of DGJ N5 to both catalytic residues, each site
print("\nDGJ N5 distances to catalytic residues (all four sites):")
for pdb in ("3S5Y","3TV8"):
    s = p.get_structure(pdb, f"data/{pdb}.pdb")
    for chid in ("A","B"):
        c = s[0][chid]
        dgj_r = lig(c,"DGJ"); n5=[a for a in dgj_r if a.name=="N5"][0]
        out=[]
        for rn in (170,231):
            r=[x for x in c if x.id[1]==rn][0]
            ds=[np.linalg.norm(n5.coord-a.coord) for a in r if a.name in ("OD1","OD2")]
            out.append(f"Asp{rn}={min(ds):.2f}" if ds else f"Asp{rn}=n/a(side chain unresolved)")
        print(pdb, chid, "; ".join(out))
