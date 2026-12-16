from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
import numpy as np,pandas as pd,xml.etree.ElementTree as ET,gzip,json
r=Path('/app/data/raw');o=Path('/app/analysis/tables'); ref=''.join((r/'uni').read_text().splitlines()[1:]);ccd=MMCIF2Dict(str(r/'chem.cif'));pub=json.loads((r/'pubchem').read_text())['PropertyTable']['Properties'][0];print('PubChem',pub,'CCD',[(i,j) for i,j in zip(ccd['_pdbx_chem_comp_descriptor.type'],ccd['_pdbx_chem_comp_descriptor.descriptor']) if i=='InChIKey'], 'canonical BRAF residue600',ref[599]);
rows=[]
for code,lig,mode in [('3OG7','032','V600E BRAF'),('4RZV','032','V600 wild-type site BRAF, engineered R509H'),('5HES','032','ZAK'),('6U2G','ACP','BRAF nucleotide reference')]:
 d=MMCIF2Dict(str(r/(code+'.cif')))
 for key in ['_refine.ls_d_res_high','_refine.ls_R_factor_R_free','_entity.pdbx_mutation']:print(code,key,d.get(key))
 keys=['group_PDB','type_symbol','label_atom_id','label_alt_id','auth_comp_id','auth_asym_id','auth_seq_id','label_asym_id','label_entity_id','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv'];a=pd.DataFrame({k:d['_atom_site.'+k] for k in keys});a=a[a.type_symbol.ne('H')].copy();a[['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv']]=a[['Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv']].astype(float);p=a[a.group_PDB.eq('ATOM')];print(code,'mode',mode,'600 in ATOM coords',p[p.auth_seq_id.eq('600')][['auth_asym_id','auth_comp_id']].drop_duplicates().values.tolist())
 if code!='5HES':
  k='_pdbx_poly_seq_scheme.';cols=['asym_id','seq_id','pdb_seq_num','auth_seq_num','mon_id','auth_mon_id'];print(code,'polymer scheme 600', [a for a in zip(*(d[k+i] for i in cols)) if a[2]=='600'])
  for ch in p.auth_asym_id.unique():
   c=p[p.auth_asym_id.eq(ch)]; ca=c[c.label_atom_id.eq('CA')]; print(code,'chain',ch,'canonical numbering check residues 595–605',[(n,aa,ref[int(n)-1]) for n,aa in ca[['auth_seq_id','auth_comp_id']].values if n.isdigit() and 595<=int(n)<=605])
 x=r/(code.lower()+'_validation.xml.gz'); val=[]
 if x.exists():
  for v in ET.parse(gzip.open(x)).iter('ModelledSubgroup'):
   if v.get('resname')==lig:val.append({k:v.get(k) for k in ['chain','resnum','NatomsEDS','rscc','rsr','avgoccu','owab']})
 print(code,'density validation',val)
 for k,b in a[a.auth_comp_id.eq(lig)].groupby(['auth_asym_id','auth_seq_id','label_asym_id']):
  xyz=['Cartn_x','Cartn_y','Cartn_z']; dd=cdist(b[xyz],p[xyz]);mins=dd.min(axis=0); hits=p.assign(dist=mins).sort_values('dist').drop_duplicates(['auth_asym_id','auth_seq_id']);print(code,'ligand',k,'atoms',len(b),'occupancy/b',b.occupancy.min(),round(b.B_iso_or_equiv.mean(),2),'nearest residues <=4 Å',[(aa+n+'@'+ch,round(dis,2)) for ch,n,aa,dis in hits[hits.dist.le(4)][['auth_asym_id','auth_seq_id','auth_comp_id','dist']].values]); print('600 minimum distance by chain',hits[hits.auth_seq_id.eq('600')][['auth_asym_id','auth_comp_id','dist']].round({'dist':2}).values.tolist());
  for ix,rr in hits[hits.dist.le(4)].iterrows():
   jj=int(np.argmin(dd[:,p.index.get_loc(ix)]));rows.append([code,*k,rr.auth_asym_id,rr.auth_seq_id,rr.auth_comp_id,rr.label_atom_id,b.iloc[jj].label_atom_id,rr.dist])
pd.DataFrame(rows,columns=['pdb','ligand_auth_chain','ligand_auth_res','ligand_label_chain','protein_chain','resnum','residue','protein_atom','ligand_atom','distance_angstrom']).to_csv(o/'ligand_contacts.csv',index=False)
