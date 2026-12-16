from Bio.PDB import PDBParser
import numpy as np
p=PDBParser(QUIET=True)
for fn in ['3S5Y','3TV8','3GXN','3GXP']:
 s=p.get_structure(fn,f'/app/analysis/{fn}.pdb')
 print('\n',fn,'chains',[c.id for c in s[0]])
 for c in s[0]:
  dg=[r for r in c if r.resname=='DGJ']
  if dg:
   for r in dg:
    print(' DGJ chain',c.id,'id',r.id,'occ',[a.occupancy for a in r], 'atoms',[a.name for a in r])
