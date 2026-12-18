from pathlib import Path
import json,numpy as np,pandas as pd,gemmi
from scipy.stats import norm
root=Path('/app')
print('=== 1. Raw coordinate and assembly records ===')
fields=['group_PDB','id','label_atom_id','auth_asym_id','auth_comp_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z']
for pdb in ['3TCT','4HIS','8E7D','8G9R','9PX9']:
 local=root/'data/structures'/f'{pdb}.cif'
 if not local.exists():
  import requests
  r=requests.get('https://files.rcsb.org/download/'+pdb+'.cif',timeout=60);r.raise_for_status();local.write_bytes(r.content)
 doc=gemmi.cif.read(str(local))[0]
 atoms=pd.DataFrame([list(row) for row in doc.find('_atom_site.',fields)],columns=['group','id','atom','chain','residue','resid','x','y','z'])
 proteins=atoms[atoms.group=='ATOM'].copy();ligands=atoms[atoms.residue=='3MI'].copy()
 for frame in [proteins,ligands]:
  for coordinate in ['x','y','z']:frame[coordinate]=frame[coordinate].astype(float)
 print(pdb,'source_tissue',list(doc.find_values('_entity_src_nat.tissue')),'assembly_tetramer',list(doc.find_values('_pdbx_struct_assembly.oligomeric_count')),'protein_records',len(proteins),'ligand_records',len(ligands))
 if pdb in ['3TCT','4HIS']:
  print('assembly_generators',list(doc.find_mmcif_category('_pdbx_struct_assembly_gen.')))
  print('symmetry_operators',list(doc.find_mmcif_category('_pdbx_struct_oper_list.')))
  print('ligand_contacts_asu')
  contacts=[]
  for _,lig in ligands.iterrows():
   coords=proteins[['x','y','z']].to_numpy(float)-lig[['x','y','z']].to_numpy(float);distance=np.linalg.norm(coords,axis=1)
   for row in proteins[distance<4.0].itertuples():contacts.append((lig.chain,lig.resid,row.chain,row.residue,row.resid))
  print(contacts)
 # Generate PDB-authored assembly in the library, with source coordinates used for my contact test.
 st=gemmi.read_structure(str(local));st.setup_entities()
 if len(st.assemblies):
  assembly=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.AddNumber)
  lig=[];pro=[]
  positions=[]
  # AddNumber changes names; record every original chain copy using subchains of model.
  print('assembly_polymer_chains',len([c for c in assembly if len(c.get_polymer())]))
  for c in assembly:
   residues=[r for r in c if r.het_flag=='A'];non=[r for r in c if r.name=='3MI']
   if residues:pro.append((c.name,residues))
   if non:lig.append((c.name,non))
  def centroid(rs):
   a=np.array([[a.pos.x,a.pos.y,a.pos.z] for r in rs for a in r if a.name=='CA'])
   return a.mean(axis=0) if len(a) else np.full(3,np.nan)
  print('chain_centroids',[(name,np.round(centroid(rs),3).tolist(),len(rs)) for name,rs in pro])
  def mindist(res1,res2):
   v1=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in res1]);v2=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in res2]);return np.linalg.norm(v1[:,None]-v2[None],axis=-1).min()
  interlig=[]
  for channel,reslig in lig:
   for residues in reslig:
    distances=[(cname,r,mindist(residues,r)) for cname,reslist in pro for r in reslist]
    contacts=[(chain,r.seqid.num,r.name,dis) for chain,r,dis in distances if dis<4.0]
    interlig.append((channel,residues.seqid.num,contacts))
  print('assembled_ligand_contacts',interlig)
 else:
  print('no authored assembly generator')
 raw=root/'analysis/raw_core_records.json'
print('=== 2. Human fibrils: explicit deposited sample fields ===')
for pdb in ['8E7D','8G9R','9PX9']:
 b=gemmi.cif.read(str(root/'data/structures'/f'{pdb}.cif'))[0]
 d={cat:[list(row) for row in b.find_mmcif_category(cat)] for cat in ['_struct_ref_seq_dif.','_entity_src_nat.']}
 print(pdb,json.dumps(d))
 print('resolution',list(b.find_values('_em_3d_reconstruction.resolution')),'seq',list(b.find_values('_entity_poly.pdbx_seq_one_letter_code_can')))
print('=== 3. Wild-type and specific pathogenic variants in germline records ===')
x=json.load(open(root/'analysis/clinvar_v122.json'))['13426']
print('ClinVar V122 UID/accession',x['accession'],x['title'],x['germline_classification']['description'],x['germline_classification']['review_status'])
print('diseases',sorted(set(t['trait_name'] for t in x['germline_classification']['trait_set'])))
print('aliases',x['variation_set'][0]['aliases'],'rsid',[i['db_id'] for i in x['variation_set'][0]['variation_xrefs'] if i['db_source']=='dbSNP'])
print('=== 4. Raw FinnGen association calculation ===')
fg=json.load(open(root/'analysis/finngen_ttr_results.json'))
anno=fg['anno']['18-31598655-G-A'];print('allele annotation',anno)
out=[]
for v in fg['results']:
 if v['variant']!='18-31598655-G-A':continue
 pheno=v['pheno']
 if pheno['code'] in ['I9_CARDMYO','I9_CARDMYORESTR','I9_HEARTFAIL','I9_NONISCHCARDMYOP','I9_NONISCHCARDMYOP_STRICT']:
  if v['beta_chip'] is None:continue
  se=v['sebeta_chip'];row={'phenocode':pheno['code'],'phenotype':pheno['name'],'beta':v['beta_chip'],'se':se,'OR':np.exp(v['beta_chip']),'lower_OR':np.exp(v['beta_chip']-norm.ppf(.975)*se),'upper_OR':np.exp(v['beta_chip']+norm.ppf(.975)*se),'p':10**(-v['mlogp_chip'])};out.append(row);print(row)
print('No reciprocal/cross ancestry effect can be inferred from this ancestry/rare-carrier-limited single cohort.')
p=pd.read_csv(root/'analysis/heart_proteomics_results.csv')
t=p[p.gene=='TTR'].iloc[0]
print('=== 5. Heart proteome TTR result (all 114 mapped samples) ===')
print(t.to_dict())
print('delta linear ratio',2**t.delta_median,'minimum ATTR minus maximum AL normalized log2',2.561818-7.425429)
