import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.Polypeptide import protein_letters_3to1
p = MMCIFParser(QUIET=True)
s = p.get_structure("8ZML", "pdb/8ZML.cif")
chain = s[0]["A"]
# convert TPO -> THR in place (drop phosphate atoms P, O1P, O2P, O3P)
for res in chain:
    if res.id[0] == " " and res.resname == "TPO":
        res.resname = "THR"
        for atom in list(res):
            if atom.name not in ("N", "CA", "C", "O", "CB", "OG1"):
                res.detach_child(atom.id)
class ProtSelect(Select):
    def accept_residue(self, residue):
        return 1 if residue.id[0] == " " and residue.resname in protein_letters_3to1 else 0
    def accept_chain(self, chain):
        return 1 if chain.id == "A" else 0
io = PDBIO(); io.set_structure(s); io.save("dock/tnik_chainA.pdb", ProtSelect())
print("wrote dock/tnik_chainA.pdb")
