import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser, PDBIO, Select
import numpy as np
p = MMCIFParser(QUIET=True); s = p.get_structure("8ZML", "pdb/8ZML.cif")
lig = [r for r in s[0]["A"] if r.resname == "A1D8H"][0]
atoms = [a for a in lig if a.element != "H"]
centroid = np.mean([a.coord for a in atoms], axis=0)
np.save("dock/crystal_lig_centroid.npy", centroid)
class L(Select):
    def accept_residue(self, r): return 1 if r.resname == "A1D8H" else 0
    def accept_chain(self, c): return 1 if c.id == "A" else 0
io = PDBIO(); io.set_structure(s); io.save("dock/rentosertib_crystal.pdb", L())
print("heavy", len(atoms), "centroid", np.round(centroid, 3))
