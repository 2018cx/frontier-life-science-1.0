#!/usr/bin/env python3
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
for pdb in ['5TBM','5UFP']:
 D=MMCIF2Dict(f'/app/analysis/rcsb/{pdb}.cif'); e=json.load(open(f'/app/analysis/rcsb/{pdb}_entry.json'))
 print(pdb,e['struct']['title'])
 print(' method',e['exptl'][0]['method'],'resolution_A',e['refine'][0]['ls_d_res_high'],'R_work',e['refine'][0]['ls_R_factor_R_work'],'R_free',e['refine'][0]['ls_R_factor_R_free'])
 for i in range(len(D['_entity_src_gen.entity_id'])):
  print(' source',D['_entity_src_gen.entity_id'][i],D['_entity_src_gen.pdbx_gene_src_gene'][i],D['_entity_src_gen.pdbx_gene_src_scientific_name'][i],D['_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id'][i])
 print(' ligand',D['_entity.pdbx_description'][2])
 print(' sequence differences')
 for i in range(len(D['_struct_ref_seq_dif.align_id'])):
  print('  ',D['_struct_ref_seq_dif.pdbx_auth_seq_num'][i],D['_struct_ref_seq_dif.mon_id'][i],D['_struct_ref_seq_dif.db_mon_id'][i],D['_struct_ref_seq_dif.details'][i])
