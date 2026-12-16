from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.ndimage import map_coordinates
from scipy.linalg import orthogonal_procrustes
D=MMCIF2Dict('8zml.cif');T=MMCIF2Dict('7xzr.cif')
def table(d,key):return pd.DataFrame({k.split('.')[1]:v for k,v in d.items() if k.startswith('_'+key+'.')})
def atoms(d):
 a=table(d,'atom_site');a['num']=a.auth_seq_id.astype(int);return a[a.label_alt_id.isin(['.','A'])]
def xyz(a):return a[['Cartn_x','Cartn_y','Cartn_z']].values.astype(float)
a=atoms(D);b=atoms(T);seq=''.join(open('tn.fa').read().splitlines()[1:]);print(open('tn.fa').readline())
lig=a.query('label_comp_id=="A1D8H" and auth_asym_id=="A"');mol=Chem.RWMol();idx={r.label_atom_id:mol.AddAtom(Chem.Atom(r.type_symbol)) for r in lig.itertuples()}
for r in table(D,'chem_comp_bond').query('comp_id=="A1D8H"').itertuples():
 if r.atom_id_1 in idx and r.atom_id_2 in idx:mol.AddBond(idx[r.atom_id_1],idx[r.atom_id_2],{'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE}[r.value_order])
Chem.SanitizeMol(mol);pub=Chem.SDMolSupplier('rent.sdf')[0]
for m in [mol,pub]:print(m.GetNumAtoms(),m.GetNumBonds(),Chem.MolToSmiles(m),Chem.MolToInchiKey(m))
for d in (D,T):print(table(d,'chem_comp').query('id in ["ANP","A1D8H"]').to_string(index=False))
def grid(f):
 h=np.fromfile(f,'i4',256);g=np.fromfile(f,'f4',offset=1024+h[23]).reshape(h[:3][::-1]).T;g=(g-g.mean())/g.std();return lambda x:map_coordinates(g,(x*h[:3]/h.view('f4')[10:13]).T,mode='grid-wrap',order=1)
rho=grid('map.ccp4');diff=grid('diff.ccp4');rng=np.random.default_rng(44)
for ch in 'AB':
 p=a.query('auth_asym_id==@ch and group_PDB=="ATOM"');l=a.query('auth_asym_id==@ch and label_comp_id=="A1D8H"');x=xyz(l);near=cdist(x,xyz(p));print(ch,'occ',l.occupancy.unique(),'residues <=4A',p[near.min(0)<=4].num.unique());ca=p[p.label_atom_id=='CA'].set_index('num');print('CA',len(ca),'differences',[(i,r.label_comp_id,seq[i-1]) for i,r in ca.iterrows() if seq1(r.label_comp_id)!=seq[i-1]])
 for i,j in zip(*np.where(near<3.35)):
  r=p.iloc[j];print(l.iloc[i].label_atom_id,r.label_comp_id,r.num,r.label_atom_id,round(near[i,j],2))
 y=rho(x);print('map median, >1, diff range, weak atoms',np.median(y),sum(y>1),diff(x).min(),diff(x).max(),list(l.label_atom_id[y<1]));print('protein median',np.median(rho(xyz(p))))
 shift=rng.normal(size=(1000,3));shift*=4/np.linalg.norm(shift,axis=1)[:,None];null=np.median(rho((x+shift[:,None,:]).reshape(-1,3)).reshape(-1,len(x)),axis=1);print('4A shift median,95pct, >= observed',np.percentile(null,[50,95]),sum(null>=np.median(y)))
 for c in 'AB':
  cb=b.query('auth_asym_id==@c and label_atom_id=="CA"').set_index('num');n=b.query('label_comp_id=="ANP" and auth_asym_id==@c');common=ca.index.intersection(cb.index);site=common[cdist(xyz(cb.loc[common]),xyz(n)).min(1)<9]
  for ids in [site,common]:
   u,v=xyz(cb.loc[ids]),xyz(ca.loc[ids]);R=orthogonal_procrustes(u-u.mean(0),v-v.mean(0))[0];assert np.linalg.det(R)>0
   fit=lambda q:(q-u.mean(0))@R+v.mean(0);dist=cdist(x,fit(xyz(n)));print(ch,c,len(ids),'rmsd %.3f min %.3f ligand atoms within 2A %d ANP atoms'%(np.sqrt(((fit(u)-v)**2).sum(1).mean()),dist.min(),sum(dist.min(1)<2)),list(n.label_atom_id[dist.min(0)<2]))
