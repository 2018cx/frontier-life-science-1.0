"""Rigid-body placement test: can the omeprazole-derived benzimidazolyl-S group be attached to a
given cysteine as a mixed disulfide without clashing with the protein?
This is a geometric feasibility (prediction) test, not a binding measurement."""
import gzip, json, numpy as np, sys
from Bio.PDB import PDBParser
from Bio import Align, SeqIO
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import AllChem

def load(pid): return PDBParser(QUIET=True).get_structure(pid, gzip.open(f"pdb/{pid}.pdb.gz","rt"))
def uni(acc):
    r = list(SeqIO.parse(f"uniprot/{acc}.fasta","fasta")); return str(r[0].seq) if r else ""
hA, pA = uni("P20648"), uni("P19156")
al = Align.PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1
al.open_gap_score=-10; al.extend_gap_score=-0.5
def amap(a,b):
    m={}
    for (a0,a1),(b0,b1) in zip(*al.align(a,b)[0].aligned):
        for k in range(a1-a0): m[a0+k+1]=b0+k+1
    return m
h2p = amap(hA,pA); p2h = {v:k for k,v in h2p.items()}
DRUG = {"HKT","8WX","8CK","PWI","8BN","8CE","8BZ","PXR","PZ0","UOU","J3C"}

# fragment to attach: 5-methoxy-1H-benzimidazol-2-yl-S (the part retained in the disulfide adduct)
frag = Chem.AddHs(Chem.MolFromSmiles("COc1ccc2nc(S)[nH]c2c1"))
AllChem.EmbedMolecule(frag, AllChem.ETKDGv3()); AllChem.MMFFOptimizeMolecule(frag)
conf = frag.GetConformer()
F = np.array([list(conf.GetAtomPosition(i)) for i in range(frag.GetNumAtoms())])
heavy = [i for i in range(frag.GetNumAtoms()) if frag.GetAtomWithIdx(i).GetAtomicNum()>1]
Sidx = [i for i in heavy if frag.GetAtomWithIdx(i).GetSymbol()=="S"][0]
F = F - F[Sidx]                     # put the reactive S at the origin
F = F[heavy]                        # heavy atoms only
print("fragment heavy atoms:", len(F))

def fib_sphere(n):
    i = np.arange(n)+0.5
    phi = np.arccos(1-2*i/n); th = np.pi*(1+5**0.5)*i
    return np.stack([np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi), np.cos(phi)],1)

def rot_axis(axis, ang):
    axis = axis/np.linalg.norm(axis)
    x,y,z = axis; c,s = np.cos(ang), np.sin(ang); C=1-c
    return np.array([[c+x*x*C, x*y*C-z*s, x*z*C+y*s],
                     [y*x*C+z*s, c+y*y*C, y*z*C-x*s],
                     [z*x*C-y*s, z*y*C+x*s, c+z*z*C]])

def test(pid, resnum, n_dir=300, n_rot=36, d_ss=2.05, clash_cut=2.5, contact_cut=4.0):
    S = load(pid); A = S[0]["A"]
    res = [r for r in A if r.id[0]==" "]
    seq = "".join(seq1(r.get_resname()) for r in res)
    idx2num = {i+1:r.id[1] for i,r in enumerate(res)}
    u2idx = amap(pA, seq); num2u = {idx2num[i]:u for u,i in u2idx.items() if i in idx2num}
    tgt = [r for r in res if r.id[1]==resnum][0]
    assert tgt.get_resname()=="CYS" and "SG" in tgt
    sg = tgt["SG"].coord
    # protein heavy atoms (exclude the target cysteine's SG/CB/CA and all hetero)
    prot = []
    for r in res:
        for a in r:
            if a.element=="H": continue
            if r.id[1]==resnum and a.get_name() in ("SG","CB","CA"): continue
            prot.append(a.coord)
    prot = np.array(prot)
    dirs = fib_sphere(n_dir)
    best=None; n_clashfree=0; n_total=0; scores=[]
    for d in dirs:
        pos = sg + d*d_ss
        axis = d
        for k in range(n_rot):
            R = rot_axis(axis, 2*np.pi*k/n_rot)
            P = F @ R.T + pos
            D = np.linalg.norm(P[:,None,:] - prot[None,:,:], axis=2)   # frag x prot
            nclash = int((D < clash_cut).sum())
            ncontact = int((D < contact_cut).sum())
            n_total += 1
            if nclash==0:
                n_clashfree += 1
                scores.append(ncontact)
                if best is None or ncontact > best[0]:
                    best = (ncontact, P.copy(), nclash)
    u = num2u.get(resnum)
    out = dict(pid=pid, pdb_res=resnum, uniprot_pig=u, human=p2h.get(u), poses=n_total,
               clashfree=n_clashfree, frac_clashfree=n_clashfree/n_total,
               best_contacts=(best[0] if best else None),
               median_contacts_clashfree=(float(np.median(scores)) if scores else None))
    print(f"  {pid} Cys{resnum} (human {out['human']}): {out['clashfree']}/{n_total} clash-free poses "
          f"({out['frac_clashfree']*100:.1f}%), best pose contacts={out['best_contacts']}, "
          f"median contacts among clash-free={out['median_contacts_clashfree']}")
    return out

results = []
print("\n### adduct placement in the blocker pocket (5YLU, blocker removed from the atom set)")
for rn in [813, 120, 822, 111, 321]:
    results.append(test("5YLU", rn))
print("\n### same test in the K+-bound, blocker-free structure 6JXH")
for rn in [813, 120, 822, 111]:
    results.append(test("6JXH", rn))
json.dump(results, open("adduct_fit.json","w"), indent=1, default=lambda o: o.item() if hasattr(o,"item") else str(o))
