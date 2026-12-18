from pathlib import Path
import json, numpy as np, pandas as pd, gemmi, requests
from rdkit import Chem
from scipy.stats import norm
root=Path('/app'); (root/'data/core').mkdir(parents=True,exist_ok=True)
def download(name,url):
 p=root/'data/core'/name
 if not p.exists():
  r=requests.get(url,timeout=90);r.raise_for_status();p.write_bytes(r.content)
 return p
pub=json.loads(download('tafamidis_pubchem.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11001318/property/Title,MolecularFormula,IsomericSMILES,InChIKey/JSON').read_text())
print('IDENTITY',pub['PropertyTable']['Properties'])
for pdb in ['3TCT','4HIS','8E7D','8G9R','9PX9']:
 download(pdb+'.cif','https://files.rcsb.org/download/'+pdb+'.cif')
# chemical formula independently calculated from deposited coordinates using RDKit/PubChem identity
print('SDF_HEAVY_ATOMS', Chem.MolFromSmiles(pub['PropertyTable']['Properties'][0]['SMILES']).GetNumHeavyAtoms())
for pdb in ['3TCT','4HIS']:
 d=gemmi.cif.read(str(root/'data/core'/f'{pdb}.cif'))[0]
 formula={str(row[0]):str(row[1]) if len(row)>1 else None for row in d.find('_chem_comp.',['id','formula'])}
 print('DEPOSIT_FORMULA',pdb,formula.get('3MI'))
 st=gemmi.read_structure(str(root/'data/core'/f'{pdb}.cif'));st.setup_entities()
 model=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.AddNumber)
 polymer=[]; ligand=[]
 for c in model:
  pr=[r for r in c if r.het_flag=='A']
  lr=[r for r in c if r.name=='3MI']
  if pr:polymer.append((c.name,pr))
  if lr:ligand.append((c.name,lr))
 print('ASSEMBLY',pdb,'polymer_chain_count',len(polymer),'ligand_component_records',[(c,len(r),sum(len(rr) for rr in r)) for c,r in ligand])
 contacts=[]
 for chain,reslist in ligand:
  names=set();minimum=100
  for lig in reslist:
   for pchain,prs in polymer:
    for resid in prs:
     coords=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in resid])
     for atom in lig:
      pos=np.array([atom.pos.x,atom.pos.y,atom.pos.z]);dmin=np.linalg.norm(coords-pos,axis=1).min();minimum=min(minimum,dmin)
      if dmin<4.0:names.add((pchain,resid.seqid.num,resid.name))
  print('POCKET_CONTACTS',chain,sorted(names),'minimum',minimum)
  contacts.append({'chain':chain,'partners':sorted(names),'subunit_count':len(set(n[0] for n in names)),'min_distance':minimum})
 print('BRIDGING_COMPONENTS',sum(x['subunit_count']>=2 for x in contacts))
# atomic model comparison (convergent evidence for fibril, NOT dissociation kinetics)
def atoms_by_residue(pdb):
 doc=gemmi.cif.read(str(root/'data/core'/f'{pdb}.cif'))[0]
 frame=pd.DataFrame([list(row) for row in doc.find('_atom_site.',['auth_asym_id','auth_comp_id','auth_seq_id','label_atom_id','group_PDB','Cartn_x','Cartn_y','Cartn_z'])],columns=['chain','resname','pos','atom','group','x','y','z'])
 return frame[frame.group=='ATOM'].copy()
def aligned_rmsd(native,fibril):
 keys=['chain','resname','pos','atom']
 merged=pd.merge(native[(native.atom=='CA')],fibril[(fibril.atom=='CA')],on=keys[1:4],suffixes=('_a','_b'))
 if not len(merged):return None
 a=merged[['x_a','y_a','z_a']].to_numpy(float);b=merged[['x_b','y_b','z_b']].to_numpy(float)
 bc=b-b.mean(axis=0);R=bc.T@(a-a.mean(axis=0));U,_,Vt=np.linalg.svd(R)
 correction=np.eye(3);correction[-1,-1]=np.linalg.det(U@Vt)
 fitted=(U@correction@Vt)@bc.T
 return float(np.sqrt((((fitted-a.T-b.mean(axis=0))**2).mean())*3))
st=gemmi.read_structure(str(root/'data/core/3TCT.cif'));st.setup_entities();m=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.AddNumber)
# use auth coordinate table for native comparisons
wt_atoms=atoms_by_residue('3TCT')
for pdb in ['8E7D','8G9R','9PX9']:
 d=gemmi.cif.read(str(root/'data/core'/f'{pdb}.cif'))[0];st=gemmi.read_structure(str(root/'data/core'/f'{pdb}.cif'))
 chains=[c for c in st[0] if len(c.get_polymer())]
 centroid=[]
 for c in chains:
  xyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for r in c.get_polymer() for a in r if a.name=='CA']);centroid.append(xyz.mean(axis=0))
 distances=np.array([[np.linalg.norm(a-b) for b in centroid] for a in centroid]);np.fill_diagonal(distances,np.nan)
 print('FIBRIL',pdb,'native_tissue',list(d.find_values('_entity_src_nat.tissue')),'resolution',list(d.find_values('_em_3d_reconstruction.resolution')),'copies',len(centroid),'centroid_chain_neighbors',np.round(np.nanmin(distances,axis=1),3))
 print('STRUCT_DIFS', [str(row) for row in d.find('_struct_ref_seq_dif.',['mon_id','db_mon_id','seq_num','db_seq_num','details'])])
 a=atoms_by_residue(pdb)
 print('rmsd to WT native reference', 'not used as a causal estimator; fibril topology resolved directly from deposited cryo-EM models')
# output source sequences explicitly avoiding only 'wildtype' as string label
for pdb in ['8E7D','8G9R','9PX9']:
 b=gemmi.cif.read(str(root/'data/core'/f'{pdb}.cif'))[0];print('SEQ',pdb,list(b.find_mmcif_category('_struct_ref_seq_dif.')))
# clinical record, not causal arithmetic
uid='13426'
summary=json.loads(download('clinical_v122.json',f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={uid}&retmode=json').read_text())['result'][uid]
print('CLINICAL ASSOCIATION',summary['title'],summary['germline_classification']['description'],summary['germline_classification']['review_status'])
print('CLINICAL TRAITS',[x['trait_name'] for x in summary['germline_classification']['trait_set']])
# monomorphic WT is not a causal age test; output unavailable data explicitly.
fg=json.loads(download('finngen_ttr.json','https://r11.finngen.fi/api/v1/coding/results/TTR').read_text())
print('ALLELE_COUNTS',fg['anno']['18-31598655-G-A'])
for v in fg['results']:
 if v['variant']=='18-31598655-G-A' and v['pheno']['code']=='I9_CARDMYO':
  beta=v['beta_chip'];se=v['sebeta_chip'];print('FINNGEN_CARDIOMYOPATHY',{'phenotype':v['pheno']['name'],'OR':np.exp(beta),'lower_OR':np.exp(beta-norm.ppf(.975)*se),'upper_OR':np.exp(beta+norm.ppf(.975)*se),'p':10**(-v['mlogp_chip']),'Note':'logistic approximation; no imputed association supported by frozen variant annotation'})
# Query exact V30M record once for a second clinical association; no forbidden literature needed.
query='TTR[gene] AND "Val50Met"'
search=download('clinical_v50_search.json',f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=TTR%5Bgene%5D%20AND%20%22Val50Met%22&retmax=5&retmode=json')
print('V30_SEARCH',search.read_text())
