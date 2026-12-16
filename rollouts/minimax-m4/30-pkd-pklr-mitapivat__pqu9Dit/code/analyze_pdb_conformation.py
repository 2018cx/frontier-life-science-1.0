#!/usr/bin/env python3
from Bio.PDB import PDBParser, Superimposer
import json,csv,math,os,collections
base='/app/data/raw/pdb'; parser=PDBParser(QUIET=True)
# map PDB residues to UniProt positions using precomputed table
mp=list(csv.DictReader(open('/app/analysis/tables/pdb_residue_mapping.tsv'),delimiter='\t'))
mapd=collections.defaultdict(dict)
for r in mp:
 if r['uniprot_pos']: mapd[(r['entry'],r['chain'])][int(r['uniprot_pos'])]=int(r['pdb_resid'])
def get_ca(entry,chain):
 s=parser.get_structure(entry,f'{base}/{entry}.pdb'); c=next(x for x in next(iter(s)) if x.id==chain)
 out={}
 for r in c:
  if r.id[0].strip()!='': continue
  if 'CA' in r: out[r.id[1]]=r['CA']
 return out
pairs=[('9VXP','A','9WDO','A'),('9VXP','A','9WDQ','A'),('9VXP','A','9WDT','A'),('9VXP','A','9WEZ','A'),('9WDQ','A','9WDO','A'),('9WDQ','A','9WDT','A'),('8XFD','A','14CK','A')]
core={69,70,73,354,357,358,396,397,431,432,433,436,437,440}
rows=[]
for a,ca,b,cb in pairs:
 x=get_ca(a,ca); y=get_ca(b,cb); ma=mapd[(a,ca)]; mb=mapd[(b,cb)]
 common=sorted(set(ma)&set(mb)&set(x)&set(y))
 def rmsd_for(pos):
  if len(pos)<3: return None
  fixed=[x[ma[p]] for p in pos]; moving=[y[mb[p]] for p in pos]
  sup=Superimposer(); sup.set_atoms(fixed,moving); return sup.rms
  # note Superimposer rms after superposition
 allpos=common; local=[p for p in common if p in core]
 # manually calculate after superposition using transformed coords
 fixed=[x[ma[p]] for p in common]; moving=[y[mb[p]] for p in common]
 sup=Superimposer(); sup.set_atoms(fixed,moving); rot,tran=sup.rotran
 import numpy as np
 def transformed(atom): return np.dot(atom.coord,rot)+tran
 allrmsd=math.sqrt(sum(np.sum((transformed(y[mb[p]])-x[ma[p]].coord)**2) for p in common)/len(common))
 loc=[p for p in common if p in core]
 locrmsd=math.sqrt(sum(np.sum((transformed(y[mb[p]])-x[ma[p]].coord)**2) for p in loc)/len(loc)) if loc else None
 rows.append({'entry_a':a,'chain_a':ca,'entry_b':b,'chain_b':cb,'n_common_ca':len(common),'global_ca_rmsd_A':allrmsd,'pocket_ca_rmsd_A':locrmsd,'n_pocket_ca':len(loc)})
 print(rows[-1])
with open('/app/analysis/tables/pdb_conformation_rmsd.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
