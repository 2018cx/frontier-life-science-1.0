#!/usr/bin/env python3
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
D=MMCIF2Dict('/app/analysis/rcsb/7W80.cif')
e=json.load(open('/app/analysis/rcsb/7W80_entry.json'))
print('entry',e['rcsb_id'])
print('title',e['struct']['title'])
print('method',e['exptl'][0]['method'])
print('resolution_A',e['refine'][0]['ls_d_res_high'])
print('R_work',e['refine'][0]['ls_R_factor_R_work'],'R_free',e['refine'][0]['ls_R_factor_R_free'])
print('released_experimental_data',e['rcsb_accession_info']['has_released_experimental_data'])
print('structure_factors_status',e['pdbx_database_status']['status_code_sf'])
print('inter_molecular_covalent_bonds',e['rcsb_entry_info']['inter_mol_covalent_bond_count'])
print('source_entities')
for i in range(len(D['_entity_src_gen.entity_id'])):
 print(' ',D['_entity_src_gen.entity_id'][i],D['_entity_src_gen.pdbx_gene_src_gene'][i],D['_entity_src_gen.pdbx_gene_src_scientific_name'][i],D['_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id'][i])
print('ligand',D['_entity.pdbx_description'][2],D['_pdbx_nonpoly_scheme.mon_id'][0])
