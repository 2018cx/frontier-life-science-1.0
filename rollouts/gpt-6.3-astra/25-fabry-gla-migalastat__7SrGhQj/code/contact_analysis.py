from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.Polypeptide import is_aa
import numpy as np
from scipy.spatial.distance import cdist
p=MMCIFParser(QUIET=True)
for pid in ['3S5Y','3TV8','1R46']:
 s=p.get_structure(pid,f'analysis/{pid}.cif'); model=s[0]
 print('\n',pid,'chains',[(c.id,len(list(c.get_residues()))) for c in model])
 for c in model:
  lig=[r for r in c if r.id[0].strip() and r.resname=='DGJ']
  if not lig: continue
  print(' DGJ chain',c.id,[(r.id,len(list(r.get_atoms()))) for r in lig])
  atoms=[a for r in lig for a in r if a.element not in ['H','D']]
  for chain in model:
   aa=[a for r in chain if is_aa(r,standard=True) for a in r if a.element not in ['H','D']]
   if not aa: continue
   ds=cdist([a.coord for a in aa],[a.coord for a in atoms])
   residues={}
   for i,a in enumerate(aa):
    d=ds[i].min()
    if d<4.1: residues[(a.get_parent().id[1],a.get_parent().resname)]=min(d,residues.get((a.get_parent().id[1],a.get_parent().resname),9))
   if residues: print(' contacts',chain.id,sorted((k[0],k[1],round(v,2)) for k,v in residues.items()))
