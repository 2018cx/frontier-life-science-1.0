import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
import numpy as np

p=MMCIFParser(QUIET=True); s=p.get_structure("8ZML","pdb/8ZML.cif"); model=s[0]
seq_full="".join(open("TNIK_Q9UKE5.fasta").read().split("\n")[1:])

def analyze(chain_id):
    ch=model[chain_id]
    # build full seq incl TPO as T
    seq=[]; auth_nums=[]
    for res in ch:
        if res.id[0]==" ":
            rn=res.resname
            if rn in protein_letters_3to1: seq.append(protein_letters_3to1[rn]); auth_nums.append(res.id[1])
            elif rn=="TPO": seq.append("T"); auth_nums.append(res.id[1])
    seq="".join(seq)
    off=seq_full.find(seq)
    print(f"chain {chain_id}: nres={len(seq)} offset0={off} full-length {off+1}-{off+len(seq)}; match={off>=0}")
    # author numbering equals full-length? check first auth vs off+1
    print("  first author num", auth_nums[0], "expected full num", off+1, "| last", auth_nums[-1], "expected", off+len(seq))
    lig=[r for r in ch if r.resname=="A1D8H"][0]
    mg=[r for r in ch if r.resname=="MG"]
    prot_res=[r for r in ch if r.id[0]==" " and r.resname!="TPO"]
    # heavy atom coords
    def heavy(res): return [a for a in res if a.element!="H"]
    lat=np.array([a.coord for a in heavy(lig)])
    # contacts <=4.0A
    rows=[]
    for r in prot_res:
        pa=np.array([a.coord for a in heavy(r)])
        d=np.sqrt(((pa[:,None,:]-lat[None,:,:])**2).sum(-1))
        m=d.min()
        if m<=4.0:
            i,j=np.unravel_index(d.argmin(),d.shape)
            rows.append((r.id[1], r.resname, round(float(m),2), list(heavy(r))[i].name, lig[list(heavy(lig))[j].name].name))
    print(f"  protein residues <=4A of rentosertib ({len(rows)}):")
    for rn,nm,d,pa,la in sorted(rows,key=lambda x:x[2]):
        print(f"    {nm:3s} {rn:4d} (full {rn})  d={d:5.2f}  {pa}-{la}")
    # H-bonds: N/O donors/acceptors <=3.5A, crude (no angle)
    hb=[]
    for r in prot_res:
        for a in heavy(r):
            if a.element not in ("N","O"): continue
            for b in heavy(lig):
                if b.element not in ("N","O"): continue
                d=np.linalg.norm(a.coord-b.coord)
                if d<=3.5: hb.append((r.resname,r.id[1],a.name,b.name,round(float(d),2),a.element,b.element))
    print("  candidate H-bonds (<=3.5 A, N/O only):")
    for x in hb: print("   ", x)
    if mg:
        mc=mg[0]["MG"].coord
        dl=np.sqrt(((lat-mc)**2).sum(1)).min()
        print(f"  Mg2++ at {mg[0].id[1]}: nearest ligand atom {dl:.2f} A")
    # DFG and gatekeeper
    for r in prot_res:
        if r.resname=="PHE" and r.id[1]+1 and any(x.resname=="GLY" for x in prot_res if x.id[1]==r.id[1]+1):
            pass
    return rows, hb

for cid in ["A","B"]:
    print("="*70); analyze(cid)
