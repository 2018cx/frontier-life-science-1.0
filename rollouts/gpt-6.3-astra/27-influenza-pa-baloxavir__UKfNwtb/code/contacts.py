from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.SeqUtils import seq1
from pathlib import Path
import numpy as np
for f in sorted(Path('/app/analysis/pdb').glob('*.cif')):
 s=MMCIFParser(QUIET=True).get_structure(f.stem,str(f)); m=s[0]
 ligs=[]
 for ch in m:
  for res in ch:
   if res.id[0]!=' ' and res.resname not in ('HOH','DOD'):
    if any(a.element not in ('H','D') for a in res): ligs.append((ch,res))
 print('\n',f.stem,'ligs',[(c.id,r.resname,r.id[1],len(list(r.get_atoms()))) for c,r in ligs])
 for lc,lr in ligs:
  if lr.resname not in ('E4Z',): continue
  la=[a for a in lr if a.element not in ('H','D')]; contacts={}
  for ch in m:
   for res in ch:
    if res.id[0]!=' ': continue
    ds=[float(((a-b)**2).sum()**0.5) for a in res if a.element not in ('H','D') for b in la]
    d=min(ds) if ds else 99
    if d<4.1: contacts[f'{res.resname}{res.id[1]}{ch.id}']=round(d,2)
  print(' ligand',lr.resname,'contacts',contacts)
