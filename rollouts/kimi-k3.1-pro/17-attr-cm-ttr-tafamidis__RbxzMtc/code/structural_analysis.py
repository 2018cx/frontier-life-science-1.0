import gemmi,numpy as np,json,pandas as pd,requests
from pathlib import Path
root=Path('/app')
def atom_pos(residue):
 return np.array([[a.pos.x,a.pos.y,a.pos.z] for a in residue])
def main(pdb,label):
 doc=gemmi.cif.read(str(root/'data/structures'/f'{pdb}.cif'))
 st=gemmi.make_structure_from_block(doc[0]);st.setup_entities()
 ligands=[]; proteins=[]
 for mi,model in enumerate(st):
  for chain in model:
   for res in chain:
    d={'model':mi,'chain':chain.name,'residue':res.name,'resid':res.seqid.num,'residue_object':res}
    if res.name=='3MI':ligands.append(d)
    elif res.het_flag=='A':proteins.append(d)
 print('\nENTRY',pdb,label,'resolution',doc[0].find_value('_refine.ls_d_res_high') or doc[0].find_value('_em_3d_reconstruction.resolution'))
 print('Assemblies',[(a.name,len(a.generators),a.oligomeric_details) for a in st.assemblies])
 print('Chain residue counts',[(mi,ch.name,len(ch),len(ch.get_polymer())) for mi,m in enumerate(st) for ch in m])
 print('LIGAND_RECORDS',ligands)
 source_fields=['entity_id','pdbx_gene_src_scientific_name','pdbx_gene_src_gene','pdbx_src_method']
 print('Source',[dict(zip(source_fields,map(str,b))) for b in doc[0].find('_entity_src_gen.',source_fields)])
 differences=[]
 for b in doc[0].find('_struct_ref_seq_dif.',['pdb_strand_id','mon_id','db_mon_id','seq_num','db_seq_num','details']):
  d={k:str(v) for k,v in zip(['chain','model_res','sequence_res','model_position','sequence_position','evidence'],b)};differences.append(d);print('MODEL_SEQUENCE_DIFFERENCE',d)
 contacts=[]
 for lig in ligands:
  lr=lig['residue_object']
  for p in proteins:
   if p['model']!=lig['model']:continue
   pr=p['residue_object']
   va=atom_pos(lr); vb=atom_pos(pr);dist=np.linalg.norm(va[:,None]-vb[None,:],axis=-1);ii,jj=np.unravel_index(dist.argmin(),dist.shape)
   if dist[ii,jj]<4.0:
    row={**p,'ligand_chain':lig['chain'],'ligand_resid':lig['resid'],'min_distance':dist[ii,jj],'ligand_atom':lr[ii].name,'protein_atom':pr[jj].name};contacts.append(row)
 print('CONTACTS_UNDER_4A',pd.DataFrame(contacts).to_string(index=False))
 print('ligand_contacts_per_record',pd.DataFrame(contacts).groupby(['ligand_chain','ligand_resid']).size().to_dict())
 # Dense side-chains are expected chemical detail, not a list to overinterpret.
 return {'entry':pdb,'label':label,'ligand_records':ligands,'contacts':contacts,'sequence_differences':differences}
results=[main('3TCT','wild-type+tafamidis'),main('4HIS','V122I+tafamidis'),main('8E7D','WT cardiac ex vivo fibril'),main('8G9R','WT cardiac ex vivo fibril'),main('9PX9','V122I cardiac ex vivo fibril')]
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11001318/SDF',timeout=60);r.raise_for_status();(root/'data/tafamidis.sdf').write_bytes(r.content)
print('\nPUBCHEM STRUCTURE', '\n'.join(r.text.splitlines()[:30]))
json.dump(results,open(root/'analysis/structural_results.json','w'),indent=2)
