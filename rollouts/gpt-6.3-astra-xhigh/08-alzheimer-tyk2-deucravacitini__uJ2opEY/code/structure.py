from pathlib import Path
from collections import Counter
import gzip, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from rdkit import Chem
from Bio.PDB import MMCIFParser,PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.SeqUtils import seq1
R=Path(__file__).resolve().parent.parent; D=R/'data'; A=R/'analysis'
ccd=MMCIF2Dict(str(D/'LB7.cif'))
ccd_key=next(item for typ,item in zip(ccd['_pdbx_chem_comp_descriptor.type'],ccd['_pdbx_chem_comp_descriptor.descriptor']) if typ=='InChIKey')
m=Chem.SDMolSupplier(str(D/'134821691.sdf'),removeHs=False)[0]
key=Chem.MolToInchiKey(m)
isotopes=[a.GetIsotope() for a in m.GetAtoms() if a.GetIsotope()]
cd_atom=[a.GetNeighbors()[0].GetIdx() for a in m.GetAtoms() if a.GetIsotope()]
assert len(set(cd_atom))==1
for a in m.GetAtoms(): a.SetIsotope(0)
stripped=Chem.MolToInchiKey(Chem.RemoveHs(m))
assert stripped==ccd_key
print('PubChem 134821691',key,'isotopes',isotopes,'on atom',cd_atom[0], 'isotope stripped',stripped,'CCD LB7',ccd_key)
xml=ET.fromstring(gzip.open(D/'6nzp_validation.xml.gz','rb').read())
for node in xml.iter('ModelledSubgroup'):
 if node.get('resname')=='LB7':print('wwPDB validation LB7',{k:node.get(k) for k in ['chain','resnum','rscc','rsr','avgoccu','owab']})

def structure(id):
 if id=='JAK3_AF':return PDBParser(QUIET=True).get_structure(id,D/f'{id}.pdb')[0]
 d=MMCIF2Dict(str(D/f'{id}.cif'))
 print(id,d['_struct_ref.pdbx_db_accession'],list(zip(d['_struct_ref_seq.db_align_beg'],d['_struct_ref_seq.db_align_end'])),d['_exptl.method'],d['_refine.ls_d_res_high'],d.get('_refine.ls_R_factor_R_free'),d.get('_entity.pdbx_mutation'))
 return MMCIFParser(QUIET=True).get_structure(id,D/f'{id}.cif')[0]

def prot(chain,lo=0,hi=2000):return [r for r in chain if r.id[0]==' ' and 'CA' in r and lo<=r.id[1]<=hi]
def heavy(atoms):return [a for a in atoms if a.element not in ['H','D']]
def coords(atoms):return np.array([a.coord for a in atoms])
def atomstr(a):return f'{a.parent.resname}{a.parent.id[1]}:{a.name}'

t=structure('6NZP'); comp=Counter(); contacts=[]
for chain in ['A','B']:
 tc=t[chain]; lt=next(r for r in tc if r.resname=='LB7'); lig=heavy(lt.get_atoms()); pp=heavy(a for r in prot(tc) for a in r.get_atoms()); d=cdist(coords(lig),coords(pp)); on={pp[j].parent.id[1] for i,j in zip(*np.where(d<4))}
 print('Bound',chain,len(lig),'heavy atoms',len(on),'residues <4A',len(np.where(d<4)[0]),'atom pairs <4A','closest A',d.min())
 for i,j in zip(*np.where(d<4)):
  contacts.append([chain,lig[i].name,pp[j].parent.id[1],pp[j].parent.resname,pp[j].name,d[i,j]])
 for i,j in zip(*np.where(d<3.4)):
  if lig[i].element in ['N','O'] and pp[j].element in ['N','O']:
   print('polar-neighbor',chain,lig[i].name,atomstr(pp[j]),round(d[i,j],3))
 if chain=='A':
  contact_A=on; LA=lig; ref=prot(tc); near={p.parent.id[1] for p,j in zip(pp,np.min(d,axis=0)) if j<10}
  print('contacts A',[(r.id[1],r.resname) for r in ref if r.id[1] in on]);print('pocket anchors available',len(near))
contacts=pd.DataFrame(contacts,columns=['chain','lig_atom','res_num','residue','atom','distance_A']);contacts.to_csv(A/'tyk2_contacts.csv',index=False)
# Compare the observed ligand, using a rigid structural overlay at sequence-aligned pocket C-alpha atoms.
aligner=PairwiseAligner();aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-11;aligner.extend_gap_score=-0.8
models=[('6NZP','B',575,869),('4L00','A',561,860),('4L00','B',561,860),('4FVQ','A',536,812),('8BA3','A',536,812),('JAK3_AF','A',509,803)]
rows=[]
for id,chain,lo,hi in models:
 st=t if id=='6NZP' else structure(id); q=prot(st[chain],lo,hi)
 seqa=''.join(seq1(r.resname) for r in ref);seqb=''.join(seq1(r.resname) for r in q)
 aln=aligner.align(seqa,seqb)[0]; pairs=[(ref[i],q[j]) for i,j in aln.indices.T if i>=0 and j>=0]
 pocket=[(r,s) for r,s in pairs if r.id[1] in near]
 base=coords([r['CA'] for r,s in pocket]); mov=coords([s['CA'] for r,s in pocket]); x=mov-mov.mean(0); y=base-base.mean(0)
 u,_,v=np.linalg.svd(x.T@y); sign=np.linalg.det(u@v); rot=u@np.diag([1,1,sign])@v
 align=lambda x:(x-mov.mean(0))@rot+base.mean(0)
 rmsd=np.sqrt(np.sum((align(mov)-base)**2)/len(base))
 pa=heavy(a for r in q for a in r.get_atoms()); dist=cdist(coords(LA),align(coords(pa)))
 cap=dist.min(axis=0); cl=[(atomstr(a),round(float(v),2)) for a,v in zip(pa,cap) if v<2.0]
 cl.sort(key=lambda x:x[1]); sub=[(f'{r.resname}{r.id[1]}',f'{s.resname}{s.id[1]}') for r,s in pairs if r.id[1] in contact_A]; retained=sum(a[:3]==b[:3] for a,b in sub)
 print(id,chain,'aligned pocket CAs',len(pocket),'pocket RMSD A',round(rmsd,3),'contact identities',retained,'of',len(sub),'protein atoms <2.0A',len(cl),'min A',round(dist.min(),3))
 print('  substitutions/mapping',sub);print('  overlaps',cl)
 if id=='6NZP':
  b=next(r for r in st[chain] if r.resname=='LB7'); lB={a.name:a for a in heavy(b.get_atoms())}
  print('  symmetry-independent chain pose RMSD',round(np.sqrt(np.sum((align(coords([lB[a.name] for a in LA]))-coords(LA))**2)/len(LA)),3))
 if id=='JAK3_AF':print('  predicted pocket local pLDDT median',np.median([s['CA'].bfactor for r,s in pocket]))
 rows.append(dict(id=id,chain=chain,anchors=len(pocket),rmsd=rmsd,contact_identities=retained,contact_mapped=len(sub),clashing_atoms=len(cl),min_distance=dist.min()))
pd.DataFrame(rows).to_csv(A/'jak_structural_comparisons.csv',index=False)
