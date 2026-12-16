import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
for pdb in ['7W80','5UFP']:
    d=MMCIF2Dict(f'/app/analysis/data/{pdb}_cif.cif')
    e=json.load(open(f'/app/analysis/data/{pdb}_entry.json'))
    print(f'=== {pdb} ===')
    print('title:',e['struct']['title'])
    print('method:',e['exptl'][0]['method'])
    print('resolution_A:',e['rcsb_entry_info']['resolution_combined'][0])
    for i,(desc,typ) in enumerate(zip(d['_entity.pdbx_description'],d['_entity.type']),1):
        if typ=='polymer':
            j=d['_entity_poly.entity_id'].index(str(i)); chains=d['_entity_poly.pdbx_strand_id'][j]
            src=d['_entity_src_gen.entity_id'].index(str(i))
            print('polymer',i,desc,'chains',chains,'species',d['_entity_src_gen.pdbx_gene_src_scientific_name'][src])
        elif typ=='non-polymer':
            j=d['_pdbx_entity_nonpoly.entity_id'].index(str(i)); comp=d['_pdbx_entity_nonpoly.comp_id'][j]
            print('ligand',comp,desc)
    for j,detail in enumerate(d.get('_struct_ref_seq_dif.details',[])):
        if detail=='engineered mutation':
            print('  engineered mutation:',d['_struct_ref_seq_dif.pdbx_pdb_strand_id'][j],d['_struct_ref_seq_dif.pdbx_auth_seq_num'][j],d['_struct_ref_seq_dif.mon_id'][j],'->',d['_struct_ref_seq_dif.db_mon_id'][j],'in',d['_struct_ref_seq_dif.pdbx_seq_db_accession_code'][j])
    for j,ent in enumerate(d['_struct_ref.entity_id']):
        if d['_struct_ref.db_name'][j]=='UNP':
            print('  UniProt alignment: entity',ent,d['_struct_ref.pdbx_db_accession'][j],d['_struct_ref_seq.db_align_beg'][j],'-',d['_struct_ref_seq.db_align_end'][j])
for comp in ['72Q','86D']:
    j=json.load(open(f'/app/analysis/data/{comp}_chemcomp.json'))
    syn=[x['name'] for x in j.get('rcsb_chem_comp_synonyms',[]) if x.get('type')=='Synonym']
    print(comp,'formula',j['chem_comp']['formula'],'synonyms',sorted(set(syn)))
