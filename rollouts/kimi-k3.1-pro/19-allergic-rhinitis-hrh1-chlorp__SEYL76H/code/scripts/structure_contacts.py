from Bio.PDB import PDBParser
from Bio.PDB.NeighborSearch import NeighborSearch
from pathlib import Path
p=PDBParser(PERMISSIVE=False,QUIET=True).get_structure('3RZE','/app/data/pdb/3RZE.pdb')[0]
atoms=[a for a in p.get_atoms() if a.parent.get_resname()=='5EH']
protein=[a for a in p.get_atoms() if a.parent.get_parent().id=='A' and a.parent.id[0]==' ']
ns=NeighborSearch(protein);seen=set()
for a in atoms:
 for other in ns.search(a.coord,4.5): seen.add(other.parent)
print(sorted((r.id[1],r.get_resname()) for r in seen))
Path('/app/analysis/outputs/structure_contacts.txt').write_text(str(sorted((r.id[1],r.get_resname()) for r in seen))+'\n')
