from pathlib import Path
import json,gemmi,numpy as np
root=Path('/app');results={}
ref_fields=['align_id','pdbx_pdb_id_code','mon_id','pdb_strand_id','seq_num','pdbx_pdb_ins_code','db_seq_name','db_seq_accession','db_mon_id','db_seq_num','details','auth_seq_num','pdbx_ordinal']
for pdb in ['3TCT','4HIS','8E7D','8G9R','9PX9']:
 doc=gemmi.cif.read(str(root/'data/core'/f'{pdb}.cif'))[0]
 st=gemmi.read_structure(str(root/'data/core'/f'{pdb}.cif'));st.setup_entities()
 differences=doc.find_mmcif_category('_struct_ref_seq_dif.')
 names=list(differences.tags)
 seq=[{names[i]:str(row[i]) for i in range(len(row))} for row in differences]
 results[pdb]={'method':list(doc.find_values('_exptl.method')),'resolution':list(doc.find_values('_refine.ls_d_res_high')) or list(doc.find_values('_em_3d_reconstruction.resolution')),'tissue':list(doc.find_values('_entity_src_nat.tissue')),'variant_records':seq}
 expected={'3TCT':4,'4HIS':4,'8E7D':5,'8G9R':5,'9PX9':6}
 model=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.AddNumber) if st.assemblies else st[0]
 polymer=[(chain.name,len(chain.get_polymer())) for chain in model if chain.get_polymer()]
 assert len(polymer)==expected[pdb],(pdb,polymer)
 results[pdb]['assembly']=polymer
 centroids=[]
 for chain in model:
  xyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for r in chain.get_polymer() for a in r if a.name=='CA'])
  if len(xyz):centroids.append(xyz.mean(axis=0))
 if centroids:
  results[pdb]['nearest_chain_centroids_A']=[min(np.linalg.norm(a-b) for j,b in enumerate(centroids) if i!=j) for i,a in enumerate(centroids)]
 crosses=[]
 for lchain in model:
  for lres in lchain:
   if lres.name!='3MI':continue
   contacts=[];minimum=100
   lcoords=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in lres])
   for chain in model:
    for res in chain:
     if res.het_flag!='A':continue
     distance=min(np.linalg.norm(lcoords-np.array([a.pos.x,a.pos.y,a.pos.z]),axis=1).min() for a in res)
     minimum=min(minimum,distance)
     if distance<4.0:contacts.append({'chain':chain.name,'resid':res.seqid.num,'residue':res.name,'contact_residue_min_A':distance})
   crosses.append({'chain':lchain.name,'resid':lres.seqid.num,'contacts':contacts,'minimum_A':minimum})
 results[pdb]['ligand_contacts']=crosses
 print(pdb,'resolution',results[pdb]['resolution'],'source_tissue',results[pdb]['tissue'],'chains',polymer)
 print('fibril/assembly chain centroid neighbours',results[pdb].get('nearest_chain_centroids_A'))
 print('ligand_min_distances_A',[(x['chain'],round(x['minimum_A'],4),len(set(y['chain'] for y in x['contacts']))) for x in crosses])
 if pdb in ['3TCT','4HIS']:
  assert all(len(set(y['chain'] for y in x['contacts']))>=2 for x in crosses)
 if pdb=='9PX9':assert len(seq)==6 and all(x['_struct_ref_seq_dif.mon_id']=='ILE' and x['_struct_ref_seq_dif.db_mon_id']=='VAL' and x['_struct_ref_seq_dif.pdbx_auth_seq_num']=='122' and x['_struct_ref_seq_dif.pdbx_seq_db_seq_num']=='142' for x in seq)
 if pdb=='4HIS':
  variants122=[(r.name,r.seqid.num) for chain in st[0] for r in chain if r.seqid.num==122]
  assert len(variants122)==2 and all(x==('ILE',122) for x in variants122)
  results[pdb]['modeled_122_residue_check']=variants122
print('STRUCTURE OK: source sequences, explicit authored symmetry, direct ligand/protein distances, no docking')
(root/'analysis/structure_summary.json').write_text(json.dumps(results,indent=2))
