from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
from rdkit import Chem
import numpy as np
import pandas as pd
from itertools import combinations
import gzip, json, xml.etree.ElementTree as ET
raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
def read(x): return MMCIF2Dict(raw/(x+'.cif'))
def atoms(d):
 cols='group_PDB type_symbol label_atom_id label_comp_id auth_asym_id auth_seq_id label_entity_id Cartn_x Cartn_y Cartn_z'.split()
 a=pd.DataFrame({k:d['_atom_site.'+k] for k in cols}); xyz=cols[-3:]
 a[xyz]=a[xyz].astype(float); return a
xyz=['Cartn_x','Cartn_y','Cartn_z']
m=Chem.SDMolSupplier(str(raw/'sildenafil.sdf'))[0]; key=Chem.MolToInchiKey(m)
d=read('VIA'); ccdkey=dict(zip(d['_pdbx_chem_comp_descriptor.type'],d['_pdbx_chem_comp_descriptor.descriptor']))['InChIKey']; print('PubChem SDF InChIKey',key,'PDB VIA InChIKey',ccdkey); assert key==ccdkey
records=lambda filename:{x['identifier'] for x in json.loads((raw/filename).read_text())['result_set']}
via, tau=records('VIA.json'),records('P10636.json')
print('RCSB VIA',len(via),'P10636',len(tau),'intersection',via&tau)
print('cross-check PDBe VIA',sorted(x['pdb_id'].upper() for x in json.loads((raw/'via_entries.json').read_text())['VIA']))
co=[]
for p in sorted(via|{'8BYN'}):
 d=read(p); all_a=atoms(d); lig='S9C' if p=='8BYN' else 'VIA'; a=all_a[(all_a.type_symbol!='H')&(all_a.type_symbol!='D')]; drug=a[a.label_comp_id==lig]; protein=a[a.group_PDB=='ATOM']; dist=cdist(protein[xyz],drug[xyz]); protein=protein.assign(min_A=dist.min(axis=1)); near=protein.loc[protein.min_A<=4].groupby(['auth_asym_id','auth_seq_id','label_comp_id'],as_index=False).min_A.min().sort_values('min_A');
 print(p,d['_struct_ref.pdbx_db_accession'],d.get('_refine.ls_d_res_high',d.get('_em_3d_reconstruction.resolution')),len(drug),'ligand heavy atoms',len(near),'residues within 4 A; closest:',near.head(6).to_records(index=False).tolist()); near.insert(0,'pdb',p); co.append(near)
 if p in {'1UDT','1TBF','2H42'}:
  sel=(protein.auth_seq_id=='817')&(protein.label_atom_id.isin(['NE2','OE1'])); q=protein[sel]; dd=cdist(q[xyz],drug[xyz]); i,j=np.unravel_index(dd.argmin(),dd.shape); print('  Q817 sidechain nearest ligand atom',q.iloc[i].label_atom_id,drug.iloc[j].label_atom_id,round(dd[i,j],3))
pd.concat(co).to_csv(out/'ligand_contacts.tsv',sep='\t',index=False)
with gzip.open(raw/'1udt_validation.xml.gz','rb') as f:
 for e in ET.parse(f).iter('ModelledSubgroup'):
  if e.get('resname')=='VIA': print('1UDT deposited ligand validation',{k:e.get(k) for k in ['rscc','rsr','avgoccu','ligand_geometry_outlier']})
# Align single-protofilament backbone coordinates over identical residues in common to all models.
ids=['5O3L','5O3T','6HRE','7NRQ','7NRS','7NRT','6GX5','6TJO','7P65','8BYN']; ca={}
for p in ids:
 d=read(p); a=atoms(d); a=a[(a.auth_asym_id=='A')&(a.label_atom_id=='CA')&(a.group_PDB=='ATOM')].copy(); a.auth_seq_id=a.auth_seq_id.astype(int); ca[p]=a.set_index('auth_seq_id').sort_index(); assert ca[p].index.is_unique
 print('tau chain A',p,len(a),a.auth_seq_id.min(),a.auth_seq_id.max(),d.get('_em_3d_reconstruction.resolution'))
common=sorted(set.intersection(*(set(f.index) for f in ca.values())))
seqs={tuple(f.loc[common,'label_comp_id']) for f in ca.values()}; assert len(seqs)==1
print('Identical common residues',len(common),common)
def rmsd(a,b):
 a=a-a.mean(axis=0); b=b-b.mean(axis=0); u,s,vh=np.linalg.svd(a.T@b); rot=u@np.diag([1,1,np.linalg.det(u@vh)])@vh
 return np.sqrt(np.mean(np.sum((a@rot-b)**2,axis=1)))
w=pd.DataFrame(index=ids,columns=ids,dtype=float)
for x in ids:
 for y in ids: w.loc[x,y]=rmsd(ca[x].loc[common,xyz].values,ca[y].loc[common,xyz].values)
print('CA RMSD in Å\n'+w.round(2).to_string()); w.to_csv(out/'tau_fold_rmsd.tsv',sep='\t',float_format='%.5g')
