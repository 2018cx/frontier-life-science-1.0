"""Map PDB numbering -> UniProt -> human, then measure drug-site proximity of every cysteine."""
import gzip, json, numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio import Align, SeqIO
from Bio.SeqUtils import seq1

def load(pid):
    return PDBParser(QUIET=True).get_structure(pid, gzip.open(f"pdb/{pid}.pdb.gz","rt"))
def uni(acc):
    r = list(SeqIO.parse(f"uniprot/{acc}.fasta","fasta")); return str(r[0].seq) if r else ""
seqs = {a: uni(a) for a in ["P20648","P19156","P05023","P50993","P13637"]}
al = Align.PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1
al.open_gap_score=-10; al.extend_gap_score=-0.5
def amap(a,b):
    m={}
    for (a0,a1),(b0,b1) in zip(*al.align(a,b)[0].aligned):
        for k in range(a1-a0): m[a0+k+1]=b0+k+1
    return m
h2p = amap(seqs["P20648"], seqs["P19156"])
p2h = {v:k for k,v in h2p.items()}
h2n = {a: amap(seqs["P20648"], seqs[a]) for a in ["P05023","P50993","P13637"]}

DRUGLIKE = {"HKT","8WX","8BN","8BZ","8CE","8CK","PWI","PXR","PZ0","UOU","J3C"}
ION = {"RB","K","NA","MG"}

def analyse(pid):
    S = load(pid); m = S[0]; A = m["A"]
    res = [r for r in A if r.id[0]==" "]
    pdb_seq = "".join(seq1(r.get_resname()) for r in res)
    idx2num = {i+1: r.id[1] for i,r in enumerate(res)}
    u2idx = amap(seqs["P19156"], pdb_seq)       # UniProt pig -> index in pdb_seq
    ident = sum(seqs["P19156"][u-1]==pdb_seq[i-1] for u,i in u2idx.items())/len(u2idx)
    num2u = {idx2num[i]: u for u,i in u2idx.items() if i in idx2num}
    lig = [a.coord for r in A if r.get_resname() in DRUGLIKE for a in r]
    lig_name = sorted({r.get_resname() for r in A if r.get_resname() in DRUGLIKE})
    ions = [(r.get_resname(), np.mean([a.coord for a in r],0)) for r in A if r.get_resname() in ION]
    sr = ShrakeRupley(); sr.compute(S, level="R")
    out=[]
    for r in A:
        if r.get_resname()!="CYS" or "SG" not in r: continue
        sg = r["SG"].coord
        u = num2u.get(r.id[1]); h = p2h.get(u)
        d_lig = min((float(np.linalg.norm(sg-l)) for l in lig), default=None)
        d_ion = min((float(np.linalg.norm(sg-c)) for n,c in ions), default=None)
        out.append(dict(pdb=int(r.id[1]), uniprot_pig=(int(u) if u else None), human=(int(h) if h else None),
                        sasa=float(r.sasa), d_lig=d_lig, d_ion=d_ion))
    return dict(pid=pid, ident=float(ident), n_mapped=len(u2idx), lig=lig_name, ions=[n for n,_ in ions], cys=out)

res = {}
for pid in ["5YLU","5YLV","7W4A","8IJV","6JXH"]:
    r = analyse(pid); res[pid]=r
    print(f"\n### {pid}: pig-alpha UniProt<->PDB identity {r['ident']*100:.1f}% over {r['n_mapped']} aa; drug={r['lig']} ions={r['ions']}")
    rows = sorted(r["cys"], key=lambda x: (x["d_lig"] if x["d_lig"] is not None else 1e9, -x["sasa"]))
    print(f"{'pdbCys':>7} {'pigUni':>7} {'human':>6} {'SASA':>7} {'d(drug)':>8} {'d(ion)':>7}")
    for x in rows[:5]:
        dl = f"{x['d_lig']:.2f}" if x["d_lig"] is not None else "   -"
        di = f"{x['d_ion']:.1f}" if x["d_ion"] is not None else "   -"
        print(f"{x['pdb']:7d} {str(x['uniprot_pig']):>7} {str(x['human']):>6} {x['sasa']:7.1f} {dl:>8} {di:>7}")
    if pid=="6JXH":
        x = [c for c in r["cys"] if c["pdb"]==813][0]
        print("   apo/ion-bound Cys813:", x)
json.dump(res, open("struct_cys.json","w"), indent=1)

print("\n### human ATP4A luminal Cys -> Na/K-ATPase equivalents")
for hc in [815, 824]:
    line = f"ATP4A Cys{hc} (pig UniProt {h2p[hc]}) : "
    for a,nm in [("P05023","ATP1A1"),("P50993","ATP1A2"),("P13637","ATP1A3")]:
        n = h2n[a].get(hc)
        line += f"{nm}={seqs[a][n-1]}{n}  "
    print(line)
