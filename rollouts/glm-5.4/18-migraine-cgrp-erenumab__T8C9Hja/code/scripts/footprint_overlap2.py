"""Compare the receptor footprint of bound CGRP (structure X) with the erenumab Fab footprint (6UMG), using
UniProt numbering derived by mapping each chain's residue sequence onto the UniProt sequence.
usage: footprint_overlap2.py cutoff lig.cif CGRP_chain CALCRL_chain RAMP1_chain [out_label]
Outputs: CALCRL/RAMP1 footprints, overlap, and steric clash between the superposed Fab and bound CGRP."""
import sys, numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.Data.IUPACData import protein_letters_3to1
def fasta(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))
UP={"CALCRL":fasta("/app/data/raw/uniprot_Q16602.fasta"),"RAMP1":fasta("/app/data/raw/uniprot_O60894.fasta")}
P=MMCIFParser(QUIET=True)
def chain_seq(ch):
    out=[]
    for r in ch:
        if r.id[0]==" ":
            try: out.append((r.id[1],protein_letters_3to1.get(r.resname.upper().capitalize(),"X")))
            except Exception: out.append((r.id[1],"X"))
    return out
def to_uniprot(ch,up):
    """Map PDB residue numbers to UniProt positions: choose the constant offset that maximises residue identity
    with the UniProt sequence (deposited models keep UniProt numbering but may skip numbers), keep only identical residues."""
    rs=chain_seq(ch)
    best=None
    for off in range(-40,41):
        ok=sum(1 for n,a in rs if 0<n+off<=len(up) and up[n+off-1]==a)
        if best is None or ok>best[0]: best=(ok,off)
    off=best[1]
    m={n:n+off for n,a in rs if 0<n+off<=len(up) and up[n+off-1]==a}
    return m,f"offset {off:+d}; {len(m)}/{len(rs)} residues mapped and identical to UniProt"
def contacts(st,ca,cb,cut):
    A={r.id[1]:r for r in st[0][ca] if r.id[0]==" "}; B={r.id[1]:r for r in st[0][cb] if r.id[0]==" "}
    out=[]
    for ia,a in A.items():
        for ib,b in B.items():
            d=min((x-y for x in a for y in b if x.element!="H" and y.element!="H"),default=1e9)
            if d<cut: out.append((ia,ib,float(d)))
    return out
cut=float(sys.argv[1]); lcfg,LC,LR,LE=sys.argv[2:6]
lig=P.get_structure("lig",lcfg); ab=P.get_structure("ab","/app/data/raw/pdb/6UMG.cif")
maps={}
for name,st,ch,up in (("CALCRL_lig",lig,LR,UP["CALCRL"]),("RAMP1_lig",lig,LE,UP["RAMP1"]),("CALCRL_ab",ab,"C",UP["CALCRL"]),("RAMP1_ab",ab,"R",UP["RAMP1"])):
    maps[name],how=to_uniprot(st[0][ch],up); maps[name]=maps[name] or {}; print(f"{name}: {len(maps[name])} residues mapped to UniProt ({how})")
inv={k:{v:kk for kk,v in m.items()} for k,m in maps.items()}
# superpose 6UMG CALCRL onto ligand-structure CALCRL using common UniProt positions
common=sorted(set(maps["CALCRL_lig"].values())&set(maps["CALCRL_ab"].values()))
common=[u for u in common if 23<=u<=140]
si=Superimposer()
si.set_atoms([lig[0][LR][(" ",inv["CALCRL_lig"][u]," ")]["CA"] for u in common],[ab[0]["C"][(" ",inv["CALCRL_ab"][u]," ")]["CA"] for u in common])
for ch in ("H","L","R","C"): si.apply(list(ab[0][ch].get_atoms()))
print(f"CALCRL superposition on {len(common)} CA (UniProt 23-140): RMSD {si.rms:.2f} A")
cm=sorted(set(maps["RAMP1_lig"].values())&set(maps["RAMP1_ab"].values()))
d=[np.linalg.norm(lig[0][LE][(" ",inv["RAMP1_lig"][u]," ")]["CA"].coord-ab[0]["R"][(" ",inv["RAMP1_ab"][u]," ")]["CA"].coord) for u in cm if "CA" in lig[0][LE][(" ",inv["RAMP1_lig"][u]," ")] and "CA" in ab[0]["R"][(" ",inv["RAMP1_ab"][u]," ")]]
print(f"RAMP1 check (not fitted): n={len(d)} mean CA deviation {np.mean(d):.2f} A, max {np.max(d):.2f} A")
for rec,lch,ach,key in (("CALCRL",LR,"C","CALCRL"),("RAMP1",LE,"R","RAMP1")):
    L={maps[key+"_lig"][j] for i,j,d in contacts(lig,LC,lch,cut) if j in maps[key+"_lig"]}
    A={maps[key+"_ab"][j] for i,j,d in contacts(ab,"H",ach,cut) if j in maps[key+"_ab"]}|{maps[key+"_ab"][j] for i,j,d in contacts(ab,"L",ach,cut) if j in maps[key+"_ab"]}
    A={a for a in A if a>=23}
    print(f"{rec} (UniProt numbering, {cut} A): CGRP contacts {len(L)} residues; erenumab contacts {len(A)}; shared {len(L&A)} = {100*len(L&A)/max(1,len(L)):.0f}% of CGRP footprint")
    print("   CGRP :", " ".join(map(str,sorted(L))))
    print("   erenumab:", " ".join(map(str,sorted(A))))
    print("   shared:", " ".join(map(str,sorted(L&A))))
mind=min((np.linalg.norm(x.coord-y.coord),x.get_parent().get_parent().id,x.get_parent().id[1],x.name,y.get_parent().get_parent().id,y.get_parent().id[1],y.name) for x in lig[0][LC].get_atoms() for ch in ("H","L") for y in ab[0][ch].get_atoms())
n=sum(1 for x in lig[0][LC].get_atoms() for ch in ("H","L") for y in ab[0][ch].get_atoms() if np.linalg.norm(x.coord-y.coord)<3.0)
print(f"Steric check: min atom distance CGRP vs superposed erenumab Fab = {mind[0]:.2f} A {mind[1:]}; atom pairs < 3.0 A: {n}")
