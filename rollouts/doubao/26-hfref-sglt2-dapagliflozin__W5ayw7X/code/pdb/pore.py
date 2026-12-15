import gzip, json
import numpy as np
from Bio.PDB import PDBParser, Superimposer
p=PDBParser(QUIET=True)
def load(pdb):
    s=p.get_structure(pdb, gzip.open(f"{pdb}.pdb.gz","rt")); return s[0]["A"]
def ca_map(ch):
    return {r.id[1]:r["CA"] for r in ch.get_residues() if r.id[0]==" " and "CA" in r}
ref=load("7YNK"); chs={x:load(x) for x in ["7YNK","7YNJ","8HEZ","8HIN","8HDH","7VSI","8HG7"]}
mref=ca_map(ref)
for name,ch in chs.items():
    if name=="7YNK": continue
    m=ca_map(ch); common=sorted(set(m)&set(mref))
    sup=Superimposer(); sup.set_atoms([mref[n] for n in common],[m[n] for n in common]); sup.apply(ch)
ca=np.array([r["CA"].coord for r in ref.get_residues() if r.id[0]==" " and "CA" in r])
c=ca.mean(0); w,v=np.linalg.eigh(np.cov((ca-c).T)); axis=v[:,-1]
# orientation: cytosolic TM6-TM7 loop (res 240-260) -> intracellular; NAG glycan -> extracellular
ic=np.mean([ref[(" ",n," ")]["CA"].coord for n in range(240,261) if (" ",n," ") in ref],0)
z_ic=float((ic-c)@axis)
nag=[a for r in chs["8HEZ"].get_residues() if r.get_resname()=="NAG" for a in r]
z_ec=float((np.mean([a.coord for a in nag],0)-c)@axis)
if z_ic>z_ec: axis=-axis  # ensure negative z = intracellular
z_ic=float((ic-c)@axis); z_ec=float((np.mean([a.coord for a in nag],0)-c)@axis)
print("z intracellular loop:",round(z_ic,1)," z extracellular NAG:",round(z_ec,1))
def profile(ch, lig3=None):
    coords=np.array([a.coord for r in ch.get_residues() if r.id[0]==" " for a in r
                     if a.element!="H" and a.get_name() in ("N","CA","C","O","CB")])
    z=(coords-c)@axis
    rad=np.linalg.norm(coords-c-np.outer(z,axis),axis=1)
    bins=np.arange(-35,36,2.5); out=[]
    for lo in bins:
        msk=(z>=lo)&(z<lo+2.5)
        out.append((round(lo+1.25,1), round(float(rad[msk].min()),2) if msk.any() else None))
    lz=None
    if lig3:
        lat=[a for r in ch.get_residues() if r.get_resname()==lig3 for a in r if a.element!="H"]
        lz=round(float((np.mean([a.coord for a in lat],0)-c)@axis),1)
    return out,lz
res={}
for name,lig in [("7YNK",None),("7YNJ","GYP"),("8HEZ","LE6"),("8HIN","LN9"),("8HDH","L3R")]:
    prof,lz=profile(chs[name],lig); res[name]={"profile":prof,"lig_z":lz}
    print("="*72, name, "ligand z:", lz, "(- intracellular, + extracellular)")
    print("  z:", " ".join(f"{z:>6g}" for z,r in prof))
    print("  r:", " ".join(f"{r if r is not None else '-':>6}" for z,r in prof))
print("\nGate C-alpha distances (A):")
gates={}
for name,ch in chs.items():
    def d(a,b): return float(np.linalg.norm(ch[(" ",a," ")]["CA"].coord-ch[(" ",b," ")]["CA"].coord))
    g={"EC_E99-Q457":d(99,457),"IC_A73-S393":d(73,393),"IC_A73-T290":d(73,290)}
    gates[name]=g
    print(f"  {name:5s} EC(99-457)={g['EC_E99-Q457']:5.2f}  IC(73-393)={g['IC_A73-S393']:5.2f}  IC(73-290)={g['IC_A73-T290']:5.2f}")
json.dump({"profiles":res,"gates":gates}, open("pore_profiles.json","w"), indent=1)
