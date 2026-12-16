"""Prepare receptors: keep selected protein chains, drop HETATM/water, write clean PDB."""
import sys
from Bio.PDB import PDBParser, PDBIO, Select

class ChainSel(Select):
    def __init__(self, chains): self.chains = set(chains)
    def accept_chain(self, chain): return chain.id in self.chains
    def accept_residue(self, res): return res.id[0] == " "   # standard amino acids only
    def accept_atom(self, atom): return atom.element != "H"

def prep(pdb_in, chains, pdb_out):
    p = PDBParser(QUIET=True); s = p.get_structure("x", pdb_in)
    io = PDBIO(); io.set_structure(s); io.save(pdb_out, ChainSel(chains))
    print("wrote", pdb_out)

if __name__ == "__main__":
    prep(sys.argv[1], sys.argv[2].split(","), sys.argv[3])
