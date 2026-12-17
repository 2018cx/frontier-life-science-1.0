from pathlib import Path
import json
import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
root=Path('/app/analysis/raw');out=Path('/app/analysis/results')
parser=MMCIFParser(QUIET=True); results={}
for name in ['3GXN','3HG2']:
 s=parser.get_structure(name,str(root/f'{name}.cif')); reports=[]
 for chain in s[0]:
  if chain.id not in ('A','B'):continue
  for p in [170,231]:
   cat=[a for a in chain[p] if a.element not in ('H','D')]
   nearest=[]
   for lc in s[0]:
    for r in lc:
     if r.id[0]==' ' or r.resname=='HOH':continue
     aa=[a for a in r if a.element not in ('H','D')]
     if not aa:continue
     d=float(cdist(np.array([x.coord for x in cat]),np.array([x.coord for x in aa])).min())
     nearest.append((d,lc.id,r.resname,r.id[1]))
   reports.append({'protein_chain':chain.id,'catalytic_residue':p,'nearest_nonwater_component':min(nearest) if nearest else None})
 results[name]=reports
(out/'unbound_site_occupancy.json').write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2))
