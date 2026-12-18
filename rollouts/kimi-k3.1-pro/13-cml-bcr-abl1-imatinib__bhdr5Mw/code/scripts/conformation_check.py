from Bio.PDB import PDBParser,calc_dihedral
import numpy as np
for pdb in ['1IEP','2HYY','2GQG']:
 st=PDBParser(QUIET=True).get_structure('s',f'analysis/data/{pdb}.pdb');ch=st[0]['A']
 print('STRUCTURE',pdb)
 lig=[r for r in ch if r.resname not in [' ','HOH'] and r.id[0].startswith('H_')]
 for a in lig:print('LIGAND',a.resname,len(a))
 if pdb!='2GQG':
  for atomset in [('N','CA','C','N'),('CA','C','N','CA'),('C','N','CA','C')]:
   coords=[]
   for resid,at in zip([381,382,383,384],atomset):coords.append(ch[resid][at].coord)
   print('DIHEDRAL',atomset,np.degrees(calc_dihedral(*[__import__('Bio').PDB.Vector(x) for x in coords])))
  contacts=[]
  for rr in ch:
   if rr.resname=='STI':
    for a in rr:
     if a.element not in ['N','O']:continue
     for pr in ch:
      if pr.resname in ['STI','HOH'] or pr.id[0]!=' ':continue
      for at in pr:
       if at.element not in ['N','O']:continue
       if a-at<=3.6:contacts.append((a.name,pr.resname,pr.id[1],at.name,round(a-at,3)))
  print('POLAR_CONTACTS',pdb,contacts)
 phe=ch[382];k=ch[271];e=ch[286]
 carb=[a.coord for a in phe if a.element=='C']
 print('DFG_PHE_TO_K271_NZ_E286_OE1',[min(np.linalg.norm(c-v) for v in carb) for c in [k['NZ'].coord,e['OE1'].coord]])
 # DFG direction: position of phe centroid relative to gatekeeper side-chain and ligand
