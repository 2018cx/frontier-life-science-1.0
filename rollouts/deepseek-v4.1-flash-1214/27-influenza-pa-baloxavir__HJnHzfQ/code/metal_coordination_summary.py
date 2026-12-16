#!/usr/bin/env python3
from Bio.PDB import PDBParser
import numpy as np,glob,os,collections,statistics
# For each primary ligand-bearing chain, list protein residues <=2.8 A to Mn and ligand O <=2.8 A to Mn
allrows=[]
for f in sorted(glob.glob('/app/analysis/data/*.pdb')):
 pid=os.path.basename(f)[:4];s=PDBParser(QUIET=True).get_structure(pid,f)[0]
 for ch in s:
  ligs=[r for r in ch if r.resname=='E4Z']; metals=[r for r in ch if r.resname in ('MN','MG')]
  prots=[r for r in ch if r.id[0]==' ']
  for lig in ligs:
   if not metals or not prots:continue
   # skip 304 secondary ligand because no metals linked? check
   for mt in metals:
    ma=next((a for a in mt if a.element!='H'),None)
    if ma is None:continue
    lp=[];pp=[]
    for la in lig:
     if la.element!='H':
      d=float(np.linalg.norm(ma.coord-la.coord))
      if d<=2.8:lp.append((la.name,la.element,round(d,2)))
    for r in prots:
     for ra in r:
      if ra.element in ('N','O'):
       d=float(np.linalg.norm(ma.coord-ra.coord))
       if d<=2.8:pp.append((r.resname,r.id[1],ra.name,round(d,2)))
    if lp:
     allrows.append((pid,ch.id,lig.id[1],mt.id[1],lp,pp))
for r in allrows:print(r)
# summarize metal-ligand O sets per PDB
print('summary')
for pid in sorted(set(r[0] for r in allrows)):
 z=[r for r in allrows if r[0]==pid]; print(pid,'metal_sites',len(z),'ligand_coord_atoms',sorted(set(x[0] for r in z for x in r[4])))
