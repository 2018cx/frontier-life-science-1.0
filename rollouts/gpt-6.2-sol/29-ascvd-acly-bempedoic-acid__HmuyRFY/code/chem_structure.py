from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem,RDLogger
from rdkit.Chem import rdMolDescriptors as D,Descriptors as X,rdFMCS
from pathlib import Path
from scipy.spatial.distance import cdist
import numpy as np,re,itertools,gzip,xml.etree.ElementTree as ET
R=Path('data/raw'); RDLogger.DisableLog('rdApp.warning')
def load(n):return Chem.SDMolSupplier(str(R/n),removeHs=True)[0]
def props(n,m):
 print(n,D.CalcMolFormula(m), 'MW', round(X.MolWt(m),2),'TPSA',round(D.CalcTPSA(m),2),'heavy',m.GetNumHeavyAtoms(),'rotatable',D.CalcNumRotatableBonds(m),'charge',Chem.GetFormalCharge(m),'thioester', len(m.GetSubstructMatches(Chem.MolFromSmarts('[CX3](=O)[SX2][CX4]'))), 'thioether',len(m.GetSubstructMatches(Chem.MolFromSmarts('[CX4][SX2][CX4]'))),Chem.MolToSmiles(m))
parent,coa,aco,analog,q5b=map(load,['parent','coa','aco','W1K','q5b'])
# Parent termini equivalent before coupling; join one carbonyl to the thiol of CoA, removing parent OH.
def conjugate(parent,coa):
 carbon,oxo,oh=parent.GetSubstructMatch(Chem.MolFromSmarts('[CX3](=[OX1])[OX2H1]'))
 thiol=coa.GetSubstructMatch(Chem.MolFromSmarts('[SX2H1][CX4]'))[0]+parent.GetNumAtoms()
 mol=Chem.RWMol(Chem.CombineMols(parent,coa));mol.AddBond(carbon,thiol,Chem.BondType.SINGLE);mol.RemoveAtom(oh);Chem.SanitizeMol(mol);return mol.GetMol()
met=conjugate(parent,coa)
for n,m in [('parent',parent),('CoA',coa),('acetyl-CoA',aco),('citryl-CoA',q5b),('calculated mono-bempedoyl-CoA',met),('W1K',analog)]:props(n,m)
for n,m in [('W1K',analog),('acetyl-CoA',aco),('citryl-CoA',q5b),('parent',parent)]:
 mm=rdFMCS.FindMCS([met,m],ringMatchesRingOnly=True,completeRingsOnly=True,bondCompare=rdFMCS.BondCompare.CompareOrderExact,timeout=15); print('MCS vs mono-bempedoyl-CoA',n,mm.numAtoms,'complete',not mm.canceled)
print('W1K and calculated metabolite full identity',Chem.MolToInchiKey(analog)==Chem.MolToInchiKey(met))
for k in ['6HXM','6QFB','6UV5','8G1F','9R90']:
 d=MMCIF2Dict(str(R/'pdbs'/f'{k}.cif'));print('\nPDB',k,d.get('_exptl.method'), d.get('_em_3d_reconstruction.resolution',d.get('_refine.ls_d_res_high')), list(zip(d['_entity.id'],d['_entity.pdbx_description'])))
 cols='group_PDB label_comp_id auth_asym_id auth_seq_id label_atom_id type_symbol Cartn_x Cartn_y Cartn_z'.split();rows=list(zip(*(d['_atom_site.'+c] for c in cols)))
 protein=[r for r in rows if r[0]=='ATOM' and r[5]!='H']; coords=np.array([r[6:] for r in protein],float)
 lig=[r for r in rows if r[1] in ('W1K','ACO','COA','Q5B','FLC','ADP') and r[5]!='H']; allContacts={}
 for identity,rr in itertools.groupby(sorted(lig,key=lambda r:r[1:4]),key=lambda r:r[1:4]):
  rr=list(rr);name,ch,seq=identity
  dist=cdist(np.array([r[6:] for r in rr],float),coords)
  near={}
  for row,m in zip(protein,dist.min(axis=0)):
   key=(row[2],int(row[3]),row[1]); near[key]=min(m,near.get(key,10))
  close={key:v for key,v in near.items() if v<=4.0};allContacts[identity]=close
  if ch not in ['A','B'] and name!='W1K':continue
  print(name,ch,seq,'atoms',len(rr),'contacts',len(close),'nearest', '; '.join(f'{c}:{a}{s} {v:.2f}' for (c,s,a),v in sorted(close.items(),key=lambda t:t[1])[:14]))
  if name=='W1K':
   for row in rr:
    if row[5]=='S':
     ix=rr.index(row); inds=np.argsort(dist[ix])[:5];print('W1K sulfur',row[4],[(protein[i][1:5],round(dist[ix,i],2)) for i in inds]);break
 with open(f'analysis/tables/{k}_contacts.tsv','w') as f:
  print('ligand\tligand_chain\tligand_resnum\tprotein_chain\tprotein_resnum\tprotein_aa\tmin_A',file=f)
  for ident,near in allContacts.items():
   for key,v in sorted(near.items()):print(*ident,*key,f'{v:.3f}',sep='\t',file=f)
