from Bio.PDB import FastMMCIFParser
import warnings, numpy as np
warnings.filterwarnings("ignore")
s=FastMMCIFParser(QUIET=True).get_structure("9GZ1","/app/data/rcsb/9GZ1.cif"); m=next(s.get_models())
heads=["A","B"]
lig={c:[a.get_coord() for r in m[c].get_residues() if r.resname=="XB2" for a in r if a.element!="H"] for c in heads}
prot={c:[a.get_coord() for r in m[c].get_residues() if r.id[0]==" " for a in r if a.element!="H"] for c in heads}
for c in heads:
    other="B" if c=="A" else "A"
    L=np.array(lig[c]); P=np.array(prot[other])
    d=np.sqrt(((L[:,None,:]-P[None,:,:])**2).sum(2)).min()
    own=np.sqrt(((L[:,None,:]-np.array(prot[c])[None,:,:])**2).sum(2)).min()
    print(f"head {c}: XB2 min distance to OWN head protein = {own:.1f} A | to OTHER head ({other}) = {d:.1f} A")
# head-head interface size: protein-protein residues <=5 A across heads
Pa=np.array(prot["A"]); Pb=np.array(prot["B"]); dm=np.sqrt(((Pa[:,None,:]-Pb[None,:,:])**2).sum(2))
print("min inter-head protein distance:",dm.min().round(2),"A")
# which pocket residues are within 8 A of other head
pocket=[164,167,168,666,710,711,712,713,721,722,770,774]
for c in heads:
    other="B" if c=="A" else "A"
    near=[]
    for r in m[c].get_residues():
        if r.id[0]==" " and r.id[1] in pocket:
            dd=min(np.linalg.norm(a.get_coord()-b.get_coord()) for a in r if a.element!="H" for b in m[other].get_atoms() if b.element!="H")
            if dd<=8: near.append((r.id[1],round(dd,1)))
    print(f"head {c} pocket residues within 8A of other head:",near)
