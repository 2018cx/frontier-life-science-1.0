#!/usr/bin/env python3
import csv,json,glob,os,collections,math
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
OUT='/app/analysis/outputs'
rows=list(csv.DictReader(open(OUT+'/ligand_contacts_all.csv')))
# Summarize binding-site residues by canonical alignment coordinates inferred by our manual mapping.
# Standard reference numbering for H1N1 endonuclease: use 6FS6 coordinate labels (residues 1-198 in structure).
# Build per-structure nearest distances for every protein residue to any ligand atom (all heavy atoms, <=8A)
parser=PDBParser(QUIET=True)
report=[]
for path in sorted(glob.glob('/app/analysis/data/*.pdb')):
 pid=os.path.basename(path)[:4]
 s=parser.get_structure(pid,path)[0]
 for ch in s:
  ligs=[r for r in ch if r.resname=='E4Z']
  prots=[r for r in ch if r.id[0]==' ']
  if not ligs or not prots: continue
  prot_atoms=[(a,r) for r in prots for a in r if a.element!='H']
  # entry-level residue min distance for all residues
  for lig in ligs:
   la=[a for a in lig if a.element!='H']
   if not la: continue
   D=cdist([a.coord for a in la],[a.coord for a,r in prot_atoms])
   resmin={}
   for j,(a,r) in enumerate(prot_atoms):
    d=float(D[:,j].min()); k=(r.id[1],r.resname)
    if k not in resmin or d<resmin[k]: resmin[k]=d
   report.append({'pdb':pid,'chain':ch.id,'lig_resseq':lig.id[1],'resmin':resmin})
# write long table
with open(OUT+'/pocket_residue_distances_all.csv','w',newline='') as f:
 w=csv.writer(f); w.writerow(['pdb','chain','lig_resseq','prot_resseq','prot_resname','min_dist_A','within_4p5'])
 for z in report:
  for (rs,rn),d in sorted(z['resmin'].items()):
   if d<=6.0: w.writerow([z['pdb'],z['chain'],z['lig_resseq'],rs,rn,round(d,3),int(d<=4.5)])
# Consensus pocket residues for H1N1 I38 (6FS6/7K0W/7KAF/7KBC/8T5V/8T5W): coordinate labels align directly for residues 1-198
print('summary per PDB (any chain, min across ligand instances):')
for pid in sorted(set(z['pdb'] for z in report)):
 zs=[z for z in report if z['pdb']==pid]
 allres={}
 for z in zs:
  for k,d in z['resmin'].items():
   if d<=4.5: allres.setdefault(k,[]).append(d)
 print(pid,'chains',len(zs),'n_residues<=4.5A',len(allres),'residues',','.join(f'{r}{n}:{min(ds):.2f}' for (r,n),ds in sorted(allres.items())))
# Influenza B uses different alignment offset: inspect direct coordinate labels separately.
