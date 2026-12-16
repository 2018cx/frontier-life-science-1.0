from pathlib import Path
import gemmi, collections
for f in sorted(Path('/app/data/raw').glob('*.cif.gz')):
 b=gemmi.cif.read(str(f)).sole_block()
 print(f.name, 'method',list(b.find_values('_exptl.method')),'res',list(b.find_values('_refine.ls_d_res_high')), list(b.find_values('_em_3d_reconstruction.resolution')), 'database refs',[(x[0],x[1]) for x in b.find(['_database_2.database_id','_database_2.database_code'])])
 for tags in (['_struct_ref_seq.pdbx_strand_id','_struct_ref_seq.pdbx_db_accession','_struct_ref_seq.seq_align_beg','_struct_ref_seq.seq_align_end','_struct_ref_seq.db_align_beg','_struct_ref_seq.db_align_end'],['_entity.id','_entity.type','_entity.pdbx_description'],['_pdbx_entity_nonpoly.entity_id','_pdbx_entity_nonpoly.comp_id'],['_entity_src_gen.entity_id','_entity_src_gen.pdbx_gene_src_scientific_name']):
  print([list(x) for x in b.find(tags)])
 s=gemmi.make_structure_from_block(b)
 for c in s[0]:print(c.name,collections.Counter(x.name for x in c if x.het_flag!='A' and x.name!='HOH'),[(x.seqid.num,x.name) for x in list(c)[:3]],[(x.seqid.num,x.name) for x in list(c) if x.het_flag=='A'][-3:])
