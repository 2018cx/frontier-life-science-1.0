#!/usr/bin/env python3
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
import numpy as np,pandas as pd
parser=MMCIFParser(QUIET=True); OUT='/app/analysis/results'
rows=[]
for eid,resname in [('3S5Z','GLA'),('3GXP','GLA'),('3HG5','GLA')]:
 m=parser.get_structure(eid,f'/app/analysis/raw/rcsb_cif/{eid}.cif')[0]; ns=NeighborSearch(list(m.get_atoms()))
 for ch in m:
  for lig in ch:
   if lig.resname!=resname: continue
   la=[a for a in lig if a.element!='H']; residues=set(); mind={}
   for a in la:
    for pa in ns.search(a.coord,4.0,level='A'):
     pr=pa.get_parent()
     if pr.id[0]!=' ' or pr.get_parent().id!=ch.id: continue
     d=float(np.linalg.norm(a.coord-pa.coord)); key=(pr.id[1],pr.resname)
     residues.add(key); mind[key]=min(mind.get(key,1e9),d)
   rows.append(dict(entry=eid,ligand=resname,chain=ch.id,ligand_resid=lig.id[1],contacts=';'.join(f'{p}:{n}' for p,n in sorted(residues)),n_contacts=len(residues),
                    min_distances=';'.join(f'{p}:{mind[(p,n)]:.3f}' for p,n in sorted(residues))))
df=pd.DataFrame(rows); df.to_csv(f'{OUT}/galactose_control_contacts.tsv',sep='\t',index=False)
print(df.to_string(index=False))
# Jaccard of each site's contact residue set to the 3S5Y migalastat core.
core={47,92,93,134,142,168,170,203,207,227,231}
for _,r in df.iterrows():
 s={int(x.split(':')[0]) for x in r.contacts.split(';')}
 print(r.entry,r.chain,'Jaccard vs migalastat core',len(s&core)/len(s|core),'missing',sorted(core-s),'extra',sorted(s-core))
