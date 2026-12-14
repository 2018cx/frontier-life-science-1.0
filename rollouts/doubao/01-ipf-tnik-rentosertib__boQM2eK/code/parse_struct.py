import gzip, json, warnings
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio.PDB import PDBParser
import numpy as np

p = MMCIFParser(QUIET=True)
s = p.get_structure("8ZML", "pdb/8ZML.cif")
model = s[0]
print("chains/asyms:", [c.id for c in model])

# full length TNIK
seq_full = "".join(open("TNIK_Q9UKE5.fasta").read().split("\n")[1:])

def chain_seq(chain):
    from Bio.PDB.Polypeptide import protein_letters_3to1
    out=[]
    for res in chain:
        if res.id[0]==" " and res.resname in protein_letters_3to1:
            out.append(protein_letters_3to1[res.resname])
    return "".join(out)

chains = {c.id: c for c in model}
protA = chains["A"]
seqA = chain_seq(protA)
print("crystal chain A residues:", len(seqA), "first10:", seqA[:10], "last10:", seqA[-10:])

# map crystal seq into full length TNIK (find offset)
idx = seq_full.find(seqA)
print("exact substring offset in Q9UKE5 (0-based):", idx, "=> full-length residues", (idx+1 if idx>=0 else None), "..", (idx+len(seqA) if idx>=0 else None))

# author residue numbering vs full length: build map from structure
resmap=[]  # (auth resseq, full-length number, resname)
for res in protA:
    if res.id[0]==" ":
        rn=res.id[1]
        resmap.append((rn, res.resname))
print("author numbering first/last:", resmap[0], resmap[-1])
# offset between author seq index and full length
# author resseq for i-th residue
auth_nums=[r[0] for r in resmap]
base_full = idx+1 if idx>=0 else None
def fullnum(auth):
    i = auth_nums.index(auth)
    return base_full + i

# ligand residues
for cid,ch in chains.items():
    for res in ch:
        if res.id[0].startswith("H_") or res.resname in ("A1D8H","EDO","MG"):
            occs=[a.occupancy for a in res]; bfs=[a.bfactor for a in res]
            print(f"het: chain {cid} res {res.resname} seqid {res.id[1]} natoms {len(occs)} occ {set(occs)} meanB {np.mean(bfs):.1f}")
