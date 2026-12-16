import json
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial.distance import cdist
from pathlib import Path
raw=Path('data/raw')
def cif(id):return MMCIF2Dict(str(raw/f'{id}.cif'))
def atoms(d):
 a=pd.DataFrame({k:d['_atom_site.'+k] for k in ('group_PDB','type_symbol','label_entity_id','label_comp_id','label_seq_id','auth_seq_id','label_atom_id','Cartn_x','Cartn_y','Cartn_z')});a=a[a.type_symbol!='H'].copy();a[['Cartn_x','Cartn_y','Cartn_z']]=a[['Cartn_x','Cartn_y','Cartn_z']].astype(float);return a
xyz=lambda a:a[['Cartn_x','Cartn_y','Cartn_z']].to_numpy()
def entity(d):
 return next(k for k,v in zip(d['_entity.id'],d['_entity.pdbx_description']) if 'channel subunit alpha-1S' in v or 'channel subunit alpha-1C' in v or v.endswith('channel subunit alpha'))
def chain(d):
 a=atoms(d);return a[(a.label_entity_id==entity(d)) & (a.label_seq_id!='.')]
def ca(a):return a[a.label_atom_id=='CA'].set_index('label_seq_id')
def seq(d):return d['_entity_poly.pdbx_seq_one_letter_code_can'][d['_entity_poly.entity_id'].index(entity(d))].replace('\n','')
def aln(s,t):
 aa=PairwiseAligner();aa.substitution_matrix=substitution_matrices.load('BLOSUM62');aa.open_gap_score=-10;aa.extend_gap_score=-0.5
 q=aa.align(s,t)[0];return {str(a+1):str(b+1) for a,b in zip(*q.indices) if a>=0 and b>=0}
def dist(a,b):return cdist(xyz(a),xyz(b))
def fit(x,y):
 cenx=x.mean(0); ceny=y.mean(0);u,sv,vt=np.linalg.svd((x-cenx).T@(y-ceny)); rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
 return lambda z:(z-cenx)@rot+ceny

def contact(prot,ligand,cut):
 d=dist(prot,ligand).min(axis=1);return prot.assign(distance=d).groupby('label_seq_id').distance.min().loc[lambda x:x<=cut]

if __name__ == "__main__":
 pc=json.load(open(raw/'pubchem_4485.json'))['PropertyTable']['Properties'][0];print('PubChem',pc)
 for p in ('C5U','NIF'):
  d=cif(p);key=d['_pdbx_chem_comp_descriptor.descriptor'][d['_pdbx_chem_comp_descriptor.type'].index('InChIKey')];print('CCD',p,key,d['_chem_comp.formula'],key==pc['InChIKey']);assert (key==pc['InChIKey'])==(p=='C5U')
 d0=cif('6JP5'); a=chain(d0); ca0=ca(a); atoms0=atoms(d0); drug=atoms0[atoms0.label_comp_id=='C5U']; contacts=contact(a,drug,4.0)
 print('rabbit',d0['_struct_ref.pdbx_db_accession'][0],len(drug),'ligand heavy atoms; nearest model Ca ion',dist(drug,atoms0[atoms0.label_comp_id=='CA']).min())
 for p in ('8WE8','8WE6','8HMB','8HLP'):
  d=cif(p);print(p,d['_struct.title'],d.get('_em_3d_reconstruction.resolution')); prot=chain(d); c=ca(prot); s,t=seq(d0),seq(d); mapping=aln(s,t)
  cof=atoms(d); lig=cof[cof.label_comp_id.isin(['6UB','L0K'])]; print('non-polymers',cof.loc[cof.group_PDB=='HETATM','label_comp_id'].unique())
  if p=='8HMB':
   codes=['A1AC8'];print('benidipine CCD',codes);lig=cof[cof.label_comp_id.isin(codes)]
  local=a.loc[dist(a,drug).min(1)<=8,'label_seq_id'].unique(); common=[i for i in local if i in ca0.index and mapping.get(i) in c.index]
  assert len(common)>10,(p,len(common))
  txyz=xyz(c.loc[[mapping[i] for i in common]]);rxyz=xyz(ca0.loc[common]);trans=fit(rxyz,txyz);print('local matched CA',len(common),'RMSD',np.sqrt(np.mean(np.sum((trans(rxyz)-txyz)**2,axis=1))))
  local_other=contact(prot,lig,4.) if len(lig) else pd.Series(dtype=float)
  if len(lig):print('aligned ligand nearest heavy',cdist(trans(xyz(drug)),xyz(lig)).min(),'centroid separation',np.linalg.norm(trans(xyz(drug)).mean(0)-xyz(lig).mean(0)))
  out=[]
  for i,v in sorted(contacts.items(),key=lambda x:int(x[0])):
   j=mapping.get(i); out.append([int(ca0.loc[i].auth_seq_id),s[int(i)-1],round(v,2),c.loc[j].auth_seq_id if j in c.index else '?',t[int(j)-1] if j else '-',round(local_other.get(j,np.nan),2)])
  print('contacts at 4A',out,'identical',sum(x[1]==x[4] for x in out),'shared',sum(np.isfinite(x[5]) for x in out),'of',len(out))
  pd.DataFrame(out,columns=['rabbit_resnum','rabbit_aa','nif_min_A','human_resnum','human_aa','human_ligand_min_A']).to_csv(f'analysis/tables/pocket_{p}.tsv',sep='\t',index=False)
