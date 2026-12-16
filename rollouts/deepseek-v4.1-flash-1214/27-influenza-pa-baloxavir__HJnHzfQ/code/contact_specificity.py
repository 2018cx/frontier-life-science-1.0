#!/usr/bin/env python3
"""Direct contact specificity and coordinate-consensus analysis for BXA/E4Z in experimental co-crystals.
Computes per-ligand protein heavy-atom contacts at 3.5/4.0/4.5 A, ligand buriedness via protein heavy atoms within 6A,
and metal-ligand coordination geometry. Uses only coordinates and element records from PDB files.
"""
import glob,os,csv,math,collections,json
import numpy as np
from Bio.PDB import PDBParser
parser=PDBParser(QUIET=True)
rows=[]; ligand_rows=[]; metal_rows=[]
for path in sorted(glob.glob('/app/analysis/data/*.pdb')):
 pid=os.path.basename(path)[:4]
 s=parser.get_structure(pid,path)[0]
 for ch in s:
  ligs=[r for r in ch if r.resname=='E4Z']
  prots=[r for r in ch if r.id[0]==' ']
  for lig in ligs:
   ligatoms=[a for a in lig if a.element!='H']
   pa=[(a,r) for r in prots for a in r if a.element!='H']
   if not pa or not ligatoms:continue
   D=np.array([[np.linalg.norm(x.coord-y.coord) for y,_ in pa] for x in ligatoms])
   mind=D.min(axis=0)
   # contact residues at thresholds
   crys=collections.defaultdict(list)
   for (ra,rr),d in zip(pa,mind):
    crys[(rr.resname,rr.id[1])].append((d,ra.name))
   resdist={f'{rn}{rs}':min(x[0] for x in xs) for (rn,rs),xs in crys.items()}
   n35=sum(d<=3.5 for d in resdist.values());n40=sum(d<=4.0 for d in resdist.values());n45=sum(d<=4.5 for d in resdist.values())
   # atom pairs <=4.5 and <=3.5
   lc=sum((D<=4.5).any(axis=1)); lc35=sum((D<=3.5).any(axis=1))
   # ligand burial: fraction ligand atoms with >=1 protein heavy atom within 4.5A
   ligand_rows.append({'pdb':pid,'chain':ch.id,'lig_resseq':lig.id[1],'n_res_3p5':int(n35),'n_res_4p0':int(n40),'n_res_4p5':int(n45),'n_lig_atoms_with_protein_within_4p5':int(lc),'n_lig_atoms_with_protein_within_3p5':int(lc35),'n_lig_heavy_atoms':len(ligatoms),'buried_fraction_4p5':round(float(lc/len(ligatoms)),3)})
   for k,d in resdist.items():
    if d<=4.5: rows.append({'pdb':pid,'chain':ch.id,'lig_resseq':lig.id[1],'residue':k,'min_dist_A':round(d,3)})
   # metal-ligand O coordination <=2.8A
   metals=[r for r in ch if r.resname in ('MN','MG')]
   for mt in metals:
    ma=next((a for a in mt if a.element!='H'),None)
    if ma is None:continue
    for la in ligatoms:
     d=float(np.linalg.norm(ma.coord-la.coord))
     if d<=2.8: metal_rows.append({'pdb':pid,'chain':ch.id,'metal':mt.resname,'metal_resseq':mt.id[1],'lig_atom':la.name,'dist_A':round(d,3)})
with open('/app/analysis/outputs/ligand_specificity.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(ligand_rows[0]));w.writeheader();w.writerows(ligand_rows)
with open('/app/analysis/outputs/ligand_contacts_thresholds_long.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with open('/app/analysis/outputs/metal_ligand_coordination.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(metal_rows[0]));w.writeheader();w.writerows(metal_rows)
print('ligand instances',len(ligand_rows),'contact rows<=4.5',len(rows),'metal-O pairs<=2.8',len(metal_rows))
for r in ligand_rows: print(r)
print('\nMetal-ligand coordination:')
for r in metal_rows: print(r)
