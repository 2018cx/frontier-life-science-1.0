from Bio.PDB import PDBParser, PDBIO, Select
import os
os.makedirs("docking/inputs",exist_ok=True)
p=PDBParser(QUIET=True)
class ProteinOnly(Select):
    def accept_residue(self,res): return res.id[0]==" "
    def accept_atom(self,atom): return atom.element!="H"
for pdb in ["1EQG","4PH9","4RS0","8ET0"]:
    s=p.get_structure(pdb,f"structures/{pdb}.pdb")
    io=PDBIO(); io.set_structure(s); io.save(f"docking/inputs/{pdb}_recA.pdb", ProteinOnly())
    print(pdb,"written")
