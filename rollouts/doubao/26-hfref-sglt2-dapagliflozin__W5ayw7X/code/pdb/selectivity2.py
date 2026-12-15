import gzip, json
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1
p=PDBParser(QUIET=True)
s2=json.load(open("../uniprot/P31639.json"))["sequence"]["value"]
s1=json.load(open("../uniprot/P13866.json"))["sequence"]["value"]
al=PairwiseAligner(); al.mode="global"; al.substitution_matrix=substitution_matrices.load("BLOSUM62")
al.open_gap_score=-11; al.extend_gap_score=-1
a=al.align(s2,s1)[0]
map21={}
for ai,bi in zip(a.indices[0],a.indices[1]):
    i2=int(ai)+1; j2=int(bi)+1 if bi>=0 else None
    map21.setdefault(i2,j2)
ident=sum(1 for n,m in map21.items() if m and s2[n-1]==s1[m-1]); ali=sum(1 for m in map21.values() if m)
print(f"global alignment: {ident}/{ali} = {ident/ali:.3f} identity; SGLT2 len {len(s2)}, SGLT1 len {len(s1)}")
contacts=json.load(open("contacts_clean.json"))["8HEZ"]
def grp(aa):
    g={"P":"polar","S":"polar","T":"polar","N":"polar","Q":"polar","C":"polar","K":"+","R":"+","H":"+",
       "D":"-","E":"-","A":"hydrophobic","V":"hydrophobic","L":"hydrophobic","I":"hydrophobic","M":"hydrophobic",
       "F":"aromatic","Y":"aromatic","W":"aromatic","G":"glycine"}
    return g[aa]
print(f"\n{'SGLT2':7s} {'tm':10s} {'dA':5s} {'SGLT1':7s} substitution / property")
nid=0
for c in contacts:
    n=c["res"]; m=map21[n]; aa2=protein_letters_3to1[c["aa"].title()]; aa1=s1[m-1]
    same = aa2==aa1; nid+=same
    tag="identical" if same else f"{aa2}{n}->{aa1}{m} ({grp(aa2)} -> {grp(aa1)})"
    print(f"{aa2+str(n):7s} {c['tm']:10s} {c['dist']:5.2f} {aa1+str(m):7s} {tag}")
print(f"identical contact residues: {nid}/{len(contacts)}")
# second shell: SGLT2 residues within 8 A of ligand, map to SGLT1, list substitutions
def load(x): return p.get_structure(x, gzip.open(f"{x}.pdb.gz","rt"))[0]["A"]
h=load("8HEZ")
lat=[a for r in h.get_residues() if r.get_resname()=="LE6" for a in r if a.element!="H"]
shell=set()
for r in h.get_residues():
    if r.id[0]!=" ": continue
    dd=min(float(np.linalg.norm(a.coord-x.coord)) for a in r if a.element!="H" for x in lat)
    if dd<=8.0: shell.add(r.id[1])
print("\nsecond-shell (<=8 A) non-conservative substitutions SGLT2 -> SGLT1:")
subs=[]
for n in sorted(shell):
    m=map21.get(n)
    if not m: continue
    aa2=s2[n-1]; aa1=s1[m-1]
    if aa2!=aa1 and grp(aa2)!=grp(aa1):
        subs.append((n,aa2,aa1,m,grp(aa2),grp(aa1)))
        print(f"  {aa2}{n} -> {aa1}{m}  {grp(aa2)} -> {grp(aa1)}")
if not subs: print("  none — all substitutions within 8 A are same-property")
# proper superposition + local RMSD
def cam(ch): return {r.id[1]:r["CA"] for r in ch.get_residues() if r.id[0]==" " and "CA" in r}
mh=cam(h); inv={v:k for k,v in map21.items() if v}
cons=[75,80,83,84,87,98,99,102,157,286,287,290,291,321,453,454,457,526]
for x in ["7SLA","7WMV","7YNI"]:
    c1=load(x); m1=cam(c1)
    pairs=[(mh[inv[n]],a) for n,a in m1.items() if n in inv and inv[n] in mh]
    sup=Superimposer(); sup.set_atoms([q[0] for q in pairs],[q[1] for q in pairs]); sup.apply(c1)
    cp=[(mh[inv[n]],m1[n]) for n in m1 if n in inv and inv[n] in set(cons)]
    lr=np.sqrt(np.mean([(a.coord-b.coord)@(a.coord-b.coord) for a,b in cp]))
    # local C-alpha displacement per contact residue
    disp=sorted([(inv[n], round(float(np.linalg.norm(mh[inv[n]].coord-m1[n].coord)),2)) for n in m1 if n in inv and inv[n] in set(cons)], key=lambda t:-t[1])
    print(f"\n8HEZ vs {x}: overall {sup.rms:.2f} A ({len(pairs)} CA); 18-contact-site RMSD {lr:.2f} A; largest displacements {disp[:6]}")
# Na coordination in 8HEZ
ch=h
na=[a for r in ch.get_residues() if r.get_resname()=="NA" for a in r][0]
nacoord=[]
for r in ch.get_residues():
    if r.id[0]!=" ": continue
    for a in r:
        d=float(np.linalg.norm(a.coord-na.coord))
        if d<=3.0: nacoord.append((r.get_resname(),r.id[1],a.get_name(),round(d,2)))
print("\nNa+ coordination (<=3.0 A) in 8HEZ:", nacoord)
