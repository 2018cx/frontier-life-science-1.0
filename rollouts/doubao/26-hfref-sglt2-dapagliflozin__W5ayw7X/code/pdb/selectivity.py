import gzip, json
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner, substitution_matrices
p=PDBParser(QUIET=True)
up=json.load(open("../uniprot/P31639.json")); s2=up["sequence"]["value"]
up1=json.load(open("../uniprot/P13866.json")); s1=up1["sequence"]["value"]
al=PairwiseAligner(); al.mode="global"; al.substitution_matrix=substitution_matrices.load("BLOSUM62")
al.open_gap_score=-11; al.extend_gap_score=-1
a=al.align(s2,s1)[0]
# build residue-level mapping SGLT2 (1-based) -> SGLT1 (1-based)
map21={}
for ai,bi in zip(a.indices[0], a.indices[1]):
    i2=int(ai)+1; j2=(int(bi)+1 if bi>=0 else None)
    if i2 not in map21: map21[i2]=j2
contacts=json.load(open("contacts_clean.json"))["8HEZ"]
cons=[75,80,83,84,87,98,99,102,157,286,287,290,291,321,453,454,457,526]
def prop(aa):
    groups={"P":"polar","S":"polar","T":"polar","N":"polar","Q":"polar","C":"polar",
            "K":"positive","R":"positive","H":"positive",
            "D":"negative","E":"negative",
            "A":"hydrophobic","V":"hydrophobic","L":"hydrophobic","I":"hydrophobic",
            "M":"hydrophobic","F":"aromatic","Y":"aromatic","W":"aromatic","G":"gly"}
    return groups.get(aa,"?")
print(f"sequence identity (aligned): {a.score:.1f} score; length {len(s2)} vs {len(s1)}")
ident=sum(1 for n,m in map21.items() if m and s2[n-1]==s1[m-1])
ali=sum(1 for n,m in map21.items() if m)
print(f"fraction identical over aligned positions: {ident}/{ali} = {ident/ali:.3f}")
print("\n8HEZ dapagliflozin contact residues -> aligned SGLT1 position:")
print(f"{'SGLT2':8s} {'tm':6s} {'d(A)':5s} {'SGLT1':8s} {'change':10s} property")
for c in contacts:
    n=c["res"]; m=map21.get(n)
    aa2=c["aa"]; aa1=s1[m-1] if m else "-"
    chg="identical" if aa2==aa1 else f"{aa2}->{aa1}"
    pr = "same" if aa2==aa1 or prop(aa2)==prop(aa1) else f"{prop(aa2)}->{prop(aa1)}"
    star=" *consensus*" if n in cons else ""
    print(f"{aa2+str(n):8s} {c['tm']:6s} {c['dist']:5.2f} {aa1+str(m) if m else '-':8s} {chg:10s} {pr}{star}")
# structural superposition with SGLT1 structures
def load(x): return p.get_structure(x, gzip.open(f"{x}.pdb.gz","rt"))[0]["A"]
def cam(ch): return {r.id[1]:r["CA"] for r in ch.get_residues() if r.id[0]==" " and "CA" in r}
h=load("8HEZ"); mh=cam(h)
for x in ["7SLA","7WMV","7YNI"]:
    c1=load(x); m1=cam(c1)
    # map SGLT1 resseq to SGLT2 via inverse map
    inv={v:k for k,v in map21.items() if v}
    pairs=[(mh[inv[n]],a) for n,a in m1.items() if n in inv and inv[n] in mh]
    sup=Superimposer(); sup.set_atoms([q[0] for q in pairs],[q[1] for q in pairs])
    # local RMSD at 18 consensus positions
    cpairs=[(mh[inv[n]],m1[n]) for n in m1 if n in inv and inv[n] in set(cons)]
    lr=np.sqrt(np.mean([(a.coord-b.coord)@(a.coord-b.coord) for a,b in cpairs]))
    print(f"8HEZ vs {x}: overall C-alpha RMSD {sup.rms:.2f} A over {len(pairs)} residues | contact-site C-alpha RMSD {lr:.2f} A over {len(cpairs)}")
json.dump({"map21":{str(k):v for k,v in map21.items()}}, open("slc5_map.json","w"))
