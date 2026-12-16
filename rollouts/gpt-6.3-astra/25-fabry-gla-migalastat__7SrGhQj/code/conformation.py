from Bio.PDB import MMCIFParser,Superimposer
from Bio.PDB.Polypeptide import is_aa
import numpy as np
p=MMCIFParser(QUIET=True); a=p.get_structure('a','analysis/3S5Y.cif')[0]['A']; b=p.get_structure('b','analysis/1R46.cif')[0]['A']
common=[n for n in range(40,400) if n in a and n in b and is_aa(a[n],standard=True) and is_aa(b[n],standard=True)]
s=Superimposer();s.set_atoms([a[n]['CA'] for n in common],[b[n]['CA'] for n in common]);print('matched residues',len(common),'global CA RMSD',s.rms)
# apply transformation to all coords of unbound b into a
for atom in b.get_atoms(): atom.transform(s.rotran[0],s.rotran[1])
for lo,hi in [(40,400),(40,80),(80,120),(120,180),(180,240),(240,300),(300,400)]:
 ns=[n for n in common if lo<=n<=hi];r=np.sqrt(np.mean([np.sum((a[n]['CA'].coord-b[n]['CA'].coord)**2) for n in ns]));print(lo,hi,len(ns),round(r,3))
