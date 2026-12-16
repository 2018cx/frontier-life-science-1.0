"""Protein-protein interface analysis from an mmCIF file.
usage: interface.py file.cif chainA chainB [cutoff]
Lists residue pairs with any heavy-atom distance < cutoff, per-chain interface residue lists."""
import sys
from Bio.PDB import MMCIFParser
def load(path):
    return MMCIFParser(QUIET=True).get_structure("s", path)
def res(ch):
    out={}
    for r in ch:
        if r.id[0]==" ": out.setdefault(r.id[1],r)   # key by residue number, first altloc
    return out
def contacts(st, ca, cb, cut):
    ra=res(st[0][ca]); rb=res(st[0][cb]); out=[]
    for ia,a in ra.items():
        for ib,b in rb.items():
            dmin=1e9
            for x in a:
                if x.element=="H": continue
                for y in b:
                    if y.element=="H": continue
                    d=x-y
                    if d<dmin: dmin=d
            if dmin<cut: out.append((ia,a.resname,ib,b.resname,round(float(dmin),2)))
    return out
if __name__=="__main__":
    st=load(sys.argv[1]); cut=float(sys.argv[4]) if len(sys.argv)>4 else 4.0
    pairs=contacts(st,sys.argv[2],sys.argv[3],cut)
    A=sorted(set(p[0] for p in pairs)); B=sorted(set(p[2] for p in pairs))
    RA=res(st[0][sys.argv[2]]); RB=res(st[0][sys.argv[3]])
    print(f"{sys.argv[2]}-{sys.argv[3]} cutoff {cut} A: {len(pairs)} residue pairs; {len(A)} interface residues in {sys.argv[2]}, {len(B)} in {sys.argv[3]}")
    print(" ".join(f"{RA[i].resname}{i}" for i in A))
    print(" ".join(f"{RB[i].resname}{i}" for i in B))
    for p in pairs: print(p)
