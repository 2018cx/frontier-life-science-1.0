from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import numpy as np,pandas as pd,json
R=Path('data/raw');D=MMCIF2Dict(str(R/'4W9X.cif'))
def scalar(k):
 v=D[k];return v[0] if isinstance(v,list) else v
identity=[];cs=[]
for fn in ['baricitinib.sdf','3JW_ideal.sdf']:
 m=next(x for x in Chem.SDMolSupplier(str(R/fn),removeHs=False) if x)
 identity.append({'record':fn,'formula':rdMolDescriptors.CalcMolFormula(m),'canonical_smiles':Chem.MolToSmiles(Chem.RemoveHs(m)),'components':len(Chem.GetMolFrags(m)),'atoms_with_H':m.GetNumAtoms()})
print('Identity records',identity)
assert len(set(x['canonical_smiles'] for x in identity))==1
inds=[i for i,x in enumerate(D['_atom_site.label_comp_id']) if x=='3JW']
assert len(inds)==26
xyz=np.array([[float(D['_atom_site.Cartn_x'][i]),float(D['_atom_site.Cartn_y'][i]),float(D['_atom_site.Cartn_z'][i])] for i in inds])
contacts={};resB={}
for i,g in enumerate(D['_atom_site.group_PDB']):
 if g!='ATOM':continue
 b=int(D['_atom_site.auth_seq_id'][i]);pos=(b,D['_atom_site.auth_comp_id'][i]);resB.setdefault(pos,[]).append(float(D['_atom_site.B_iso_or_equiv'][i]))
 coord=np.array([float(D['_atom_site.Cartn_x'][i]),float(D['_atom_site.Cartn_y'][i]),float(D['_atom_site.Cartn_z'][i])]);dis=np.linalg.norm(xyz-coord,axis=1).min()
 if dis<5.0:contacts[pos]=min(dis,contacts.get(pos,99))
s1=json.load(open(R/'uniprot_Q2M2I8.json'))['sequence']['value'];s2=json.load(open(R/'uniprot_Q9NSY1.json'))['sequence']['value']
a=PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-4;a.extend_gap_score=-0.5
al=a.align(s1,s2)[0];s1a=str(al[0]);s2a=str(al[1]);mapb={};i=j=0
for x,y in zip(s1a,s2a):
 if x!='-':i+=1
 if y!='-':
  j+=1;mapb[j]=(i if x!='-' else None,x)
rows=[]
for (b,aa),dis in sorted(contacts.items()):
 ap,ak=mapb.get(b,(None,'-'))
 rows.append({'BMP2K_position':b,'BMP2K_aa':aa,'AAK1_position':ap,'AAK1_aa':ak,'closest_A':round(dis,3),'identical':ak==str(_ for _ in []) if False else False})
# one-letter BMP residue from atom coordinates
one={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
table=pd.DataFrame(rows);table['identical']=[aa==one[b] for aa,b in zip(table.AAK1_aa,table.BMP2K_aa)];table['mean_residue_B_A2']=[np.mean(resB[(b,aa)]) for b,aa in zip(table.BMP2K_position,table.BMP2K_aa)]
table.to_csv('analysis/tables/homolog_pocket_transfer.csv',index=False)
print('PDB',scalar('_entry.id'),'protein',scalar('_entity.pdbx_description'),'title',scalar('_struct.title'),'resolution',scalar('_refine.ls_d_res_high'),'method',scalar('_exptl.method'),'uniprot',scalar('_struct_ref_seq.pdbx_db_accession'))
print('alignment 1-based endpoints',al.aligned[0],al.aligned[-1],'identities',al.counts().identities)
print(table.to_string(index=False));print('pocket identity',int(table.identical.sum()),'of',len(table),'residues; mean ligand B',np.mean([float(D['_atom_site.B_iso_or_equiv'][i]) for i in inds]))
inventory=[]
for p in sorted((R/'structures').glob('*.cif')):
 c=MMCIF2Dict(str(p));unip=';'.join(sorted(set(c.get('_struct_ref_seq.pdbx_db_accession',[]))))
 if 'Q2M2I8' not in unip:continue
 if '_pdbx_entity_nonpoly.name' not in c:names=[]
 else:names=c['_pdbx_entity_nonpoly.name']
 resolution=c.get('_refine.ls_d_res_high',['?'])[0]
 kinases=[i for i,t in enumerate(c['_entity.pdbx_description']) if 'AP2-associated protein kinase 1' in t]
 if not kinases:continue
 description=c['_entity.pdbx_description'][kinases[0]]
 inventory.append({'PDB':p.stem,'resolution_A':resolution,'nonpolymer_names':';'.join(names),'title':' '.join(' '.join(c['_struct.title']).split())})
pd.DataFrame(inventory).to_csv('analysis/tables/AAK1_structure_inventory.csv',index=False)
print('Structures with human AAK1 accession and polymer description:')
print(pd.DataFrame(inventory).to_string(index=False))
