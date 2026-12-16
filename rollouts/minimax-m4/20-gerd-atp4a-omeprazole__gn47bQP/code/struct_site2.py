"""Luminal cysteines of the gastric H,K-ATPase: geometry, accessibility, drug-site proximity."""
import gzip, numpy as np, json
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio import Align, SeqIO
from Bio.SeqUtils import seq1

def load(pid):
    return PDBParser(QUIET=True).get_structure(pid, gzip.open(f"pdb/{pid}.pdb.gz","rt"))

def uni(acc):
    r = list(SeqIO.parse(f"uniprot/{acc}.fasta","fasta"))
    return str(r[0].seq) if r else ""

hA, pA, hNaK = uni("P20648"), uni("P19156"), uni("P05023")
al = Align.PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1
al.open_gap_score=-10; al.extend_gap_score=-0.5
def map_al(a,b):
    m={}
    for (a0,a1),(b0,b1) in zip(*al.align(a,b)[0].aligned):
        for k in range(a1-a0): m[a0+k+1]=b0+k+1
    return m
h2p, h2n = map_al(hA,pA), map_al(hA,hNaK)
print("human ATP4A Cys813 -> pig residue", h2p[813], pA[h2p[813]-1], "| human ATP1A1 equivalent:", h2n.get(813), hNaK[h2n[813]-1] if 813 in h2n else "NA")
print("human ATP4A Cys822 -> pig residue", h2p[822], pA[h2p[822]-1], "| human ATP1A1 equivalent:", h2n.get(822), hNaK[h2n[822]-1] if 822 in h2n else "NA")

S = load("5YLU"); m = S[0]
A, B = m["A"], m["B"]
# markers
bef = [a.coord for r in A if r.get_resname()=="BEF" for a in r]
nag = [a.coord for r in B if r.get_resname()=="NAG" for a in r]
lig = [a.coord for r in A if r.get_resname()=="HKT" for a in r]
mg  = [a.coord for r in A if r.get_resname()=="MG" for a in r]
bef_c, nag_c = np.mean(bef,0), np.mean(nag,0)
axis = (nag_c - bef_c); axis /= np.linalg.norm(axis)
print("P-domain BEF centroid", bef_c.round(1), "| beta-subunit NAG centroid", nag_c.round(1))
print("luminal axis (BEF->NAG)", axis.round(3), "| |BEF-NAG| = %.1f A" % np.linalg.norm(nag_c-bef_c))
lig_c = np.mean(lig,0)
print("vonoprazan centroid", lig_c.round(1), " projection on luminal axis = %.1f A (BEF=0)" % float(np.dot(lig_c-bef_c, axis)),
      " NAG projection = %.1f A" % float(np.dot(nag_c-bef_c, axis)))

# SASA on the full complex
sr = ShrakeRupley(); sr.compute(S, level="R")
cys = [r for r in A if r.get_resname()=="CYS"]
rows=[]
for r in cys:
    if "SG" not in r: continue
    sg = r["SG"].coord
    d_lig = min(np.linalg.norm(sg-l) for l in lig)
    d_nag = np.linalg.norm(sg-nag_c)
    proj = float(np.dot(sg-bef_c, axis))
    rows.append(dict(res=r.id[1], sg=sg.round(2).tolist(), sasa=float(r.sasa), d_lig=float(d_lig),
                     d_nag=float(d_nag), lum_proj=proj))
# human numbering for each pig residue
p2h = {v:k for k,v in h2p.items()}
rows.sort(key=lambda x: x["d_lig"])
print("\npig Cys residues (model), sorted by distance to bound vonoprazan:")
print(f"{'pig':>5} {'human':>6} {'SASA(A^2)':>10} {'d(vonoprazan)':>14} {'d(NAG centroid)':>15} {'luminal proj':>13}")
for x in rows:
    hres = p2h.get(x["res"], None)
    print(f"{x['res']:5d} {str(hres):>6} {x['sasa']:10.1f} {x['d_lig']:14.2f} {x['d_nag']:15.1f} {x['lum_proj']:13.1f}")
json.dump(rows, open("cys_5YLU.json","w"), indent=1)
