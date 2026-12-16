from Bio.PDB import MMCIFParser, Superimposer
import numpy as np
P=MMCIFParser(QUIET=True)
a=P.get_structure('6O2P','/app/analysis/6O2P.cif')[0]
b=P.get_structure('8EIQ','/app/analysis/8EIQ.cif')[0]
def residue(m,pos): return [r for c in m for r in c if c.id=='A' and r.id[0]==' ' and r.id[1]==pos][0]
def lig(m): return [r for c in m for r in c if r.resname=='VX7'][0]
for shell_name,positions in [('4A_shell',[305,308,309,312,930,931,932]),('TM5_only',[305,308,309,312])]:
 fixed=[residue(a,p)['CA'] for p in positions]; moving=[residue(b,p)['CA'] for p in positions]
 sup=Superimposer(); sup.set_atoms(fixed,moving); sup.apply(list(b.get_atoms()))
 la=lig(a); lb=lig(b)
 names=sorted(set(x.name for x in la.get_atoms()) & set(x.name for x in lb.get_atoms()))
 A=np.array([la[n].coord for n in names]); B=np.array([lb[n].coord for n in names])
 rmsd=np.sqrt(((A-B)**2).sum(axis=1).mean())
 print(shell_name,'CA RMSD',sup.rms,'ligand heavy-atom RMSD',rmsd,'n atoms',len(names))
