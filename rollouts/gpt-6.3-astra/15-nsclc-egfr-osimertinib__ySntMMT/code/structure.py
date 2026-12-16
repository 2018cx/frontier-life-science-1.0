from Bio.PDB import PDBParser
import numpy as np
for fn in ['4ZAU.pdb','6JWL.pdb']:
 s=PDBParser(QUIET=True).get_structure('x','/app/analysis/'+fn)
 print(fn)
 for c in s[0]:
  lig=[r for r in c if r.id[0]!=' ' and r.resname not in ('HOH','CL')]
  if not lig: continue
  for l in lig:
   la=list(l.get_atoms()); contacts=[]
   for pc in s[0]:
    for r in pc:
     if r.id[0]!=' ':continue
     ds=[a-b for a in la for b in r.get_atoms()]
     d=min(np.linalg.norm(z.get_vector().get_array()) for z in ds) if False else min(np.linalg.norm(a.coord-b.coord) for a in la for b in r.get_atoms())
     if d<4: contacts.append((r.resname,r.id[1],round(d,2)))
   print('ligand',l.resname,'heavy atoms',len(la),'contact residues <4A',contacts)
