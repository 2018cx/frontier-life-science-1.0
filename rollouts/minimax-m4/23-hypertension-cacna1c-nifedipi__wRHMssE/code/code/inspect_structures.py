#!/usr/bin/env python3
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import glob,os
for p in glob.glob('/app/analysis/data/*.cif'):
 d=MMCIF2Dict(p)
 print('\n',os.path.basename(p),d.get('_struct.title'))
 ents=list(zip(d.get('_entity.id',[]),d.get('_entity.type',[]),d.get('_entity.pdbx_description',[])))
 for e in ents: print(' entity',e)
 # ligand instances from atom_site
 cols=['group_PDB','label_comp_id','label_asym_id','auth_asym_id','label_seq_id','auth_seq_id','label_entity_id']
 rows=list(zip(*[d.get('_atom_site.'+c,[]) for c in cols]))
 seen={}
 for r in rows:
  if r[0]=='HETATM' and r[1] not in ('HOH','NAG'):
   seen.setdefault((r[1],r[2],r[3],r[5],r[4]),0); seen[(r[1],r[2],r[3],r[5],r[4])]+=1
 print(' hetero',seen)
