#!/usr/bin/env python3
import sys
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
for p in sys.argv[1:]:
 d=MMCIF2Dict(p)
 print('\nFILE',p)
 print('title',d.get('_struct.title'))
 for key in ['_entity.id','_entity.type','_entity.pdbx_description']:
  print(key,d.get(key))
 for key in ['_entity_poly.entity_id','_entity_poly.type','_entity_poly.pdbx_strand_id','_entity_poly.pdbx_seq_one_letter_code_can']:
  print(key,d.get(key))
 for key in ['_entity_non_poly.entity_id','_entity_non_poly.name','_entity_non_poly.comp_id']:
  print(key,d.get(key))
 print('chains',d.get('_atom_site.auth_asym_id') and sorted(set(d['_atom_site.auth_asym_id'])))
 print('nonpoly residues',sorted(set((a,b,c,d2) for a,b,c,d2 in zip(d['_atom_site.auth_asym_id'],d['_atom_site.auth_comp_id'],d['_atom_site.auth_seq_id'],d['_atom_site.group_PDB']) if d2=='HETATM')))
