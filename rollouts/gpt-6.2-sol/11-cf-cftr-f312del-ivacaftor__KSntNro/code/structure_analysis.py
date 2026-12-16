from pathlib import Path
import collections
from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
import numpy as np
from scipy.spatial.distance import cdist

P=Path(__file__).resolve().parent
REF=str(SeqIO.read(P/'P13569.fasta','fasta').seq)
A=PairwiseAligner(match_score=3,mismatch_score=-3,open_gap_score=-9,extend_gap_score=-.5)
print('P13569, length',len(REF),'305–320',REF[304:320], 'one-F deletion',REF[304:311]+REF[312:320])

def read(p):
 d=MMCIF2Dict(str(P/(p+'.cif')))
 seq=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split())
 ars={k:d['_atom_site.'+k] for k in ['group_PDB','label_atom_id','label_alt_id','label_comp_id','label_entity_id','auth_seq_id','label_seq_id','type_symbol','Cartn_x','Cartn_y','Cartn_z','pdbx_PDB_model_num','label_asym_id','auth_asym_id']}
 atm=[]
 for g,n,a,c,e,r,l,el,x,y,z,m,la,au in zip(*ars.values()):
  if m=='1' and a in ('.','A') and el not in ('H','D'):
   atm.append((g,n,c,e,int(r),l,la,au,np.array([float(x),float(y),float(z)])))
 protein=collections.defaultdict(dict)
 for g,n,c,e,r,l,la,au,xyz in atm:
  if g=='ATOM' and e=='1' and au=='A': protein[r][n]=(xyz,c,l)
 return d,seq,atm,protein

def meta(d,seq,protein):
 print('  ',d['_struct.title'][0],'; primary reference:',d['_struct_ref.pdbx_db_accession'][0], '; EM resolution:',d['_em_3d_reconstruction.resolution'][0])
 print('   nonpolymers:',[r for r,t in zip(d['_chem_comp.id'],d['_chem_comp.type']) if t.lower()=='non-polymer'])
 if d['_struct_ref.pdbx_db_accession'][0]!='P13569': return
 alignment=A.align(REF,seq)[0]; idx=alignment.indices
 diffs=[(i+1,REF[i],seq[j] if j>=0 else '-') for i,j in idx.T if i>=0 and (j<0 or REF[i]!=seq[j])]
 print('   primary protein vs human reference; length',len(seq),'differences within reference',diffs)
 print('   verified atom identifiers (auth, model label, residue)',[(i,protein[i]['CA'][2],protein[i]['CA'][1]) for i in (310,311,312,313,1371) if 'CA' in protein[i]])

BN={'N','CA','C','O','OXT'}
def closest(protein,lig_xyz, lig_names):
 ds={}
 for r,atoms in protein.items():
  names=list(atoms)
  m=cdist(np.array([atoms[n][0] for n in names]),lig_xyz)
  i,j=np.unravel_index(m.argmin(),m.shape)
  idx=[k for k,n in enumerate(names) if n not in BN]
  sc=m[idx,:].min() if idx else np.nan
  ds[r]=(m[i,j],atoms[names[i]][1],names[i],lig_names[j],sc)
 return ds

def kabsch(source, target):
 s=source.mean(0);t=target.mean(0)
 u,_,vt=np.linalg.svd((source-s).T@(target-t)); corr=np.diag([1,1,np.linalg.det(u@vt)])
 R=u@corr@vt
 return lambda xyz:(xyz-s)@R+t

def rms(x,y): return np.sqrt(np.mean(np.sum((x-y)**2,axis=-1)))

files={p:read(p) for p in ['6O2P','8EIQ','6O1V','6MSM','5UAK','8EIO','8EIG','7OTG']}
for p,(d,seq,atm,pr) in files.items():
 print(p); meta(d,seq,pr)
ligs={}
for p, comp in [('6O2P','VX7'),('8EIQ','VX7'),('6O1V','LJP')]:
 d,seq,atm,pr=files[p]
 lig=[(q[1],q[8],q[4],q[6],q[7]) for q in atm if q[2]==comp]
 names=[q[0] for q in lig]; xyz=np.array([q[1] for q in lig]); ligs[p]=(names,xyz)
 ds=closest(pr,xyz,names)
 print('\n',p,comp,'heavy atoms',len(lig),'ligand instance',(lig[0][2:]),'; radius counts',[(rad,sum(v[0]<=rad for v in ds.values())) for rad in (3.5,4,4.5,5,6)])
 for r in sorted(set([r for r,v in ds.items() if v[0]<=5.0]+list(range(309,318)))):
  dist,res,atom,lig_atom,sc=ds[r]; ca=pr[r].get('CA'); ca_dist=min(np.linalg.norm(xyz-ca[0],axis=1)) if ca else np.nan
  print(f'{r:4} {res:3} {atom:4} {lig_atom:4} min {dist:6.3f} sc {sc:6.3f} CA {ca_dist:6.3f}')

ref=files['6O2P'][3]; _,ref_vx=ligs['6O2P']
fit_indices=list(range(301,324))+list(range(854,879))+list(range(923,955))
for p in ['8EIQ','6O1V','6MSM','5UAK','8EIO']:
 pr=files[p][3]; ids=[i for i in fit_indices if 'CA' in ref[i] and 'CA' in pr[i]]
 source=np.array([pr[i]['CA'][0] for i in ids]); target=np.array([ref[i]['CA'][0] for i in ids]); T=kabsch(source,target)
 print('\n',p,'local fit vs 6O2P; n',len(ids),'CA RMSD (Å)',rms(T(source),target));
 for i in [310,311,312,313,315,316,931,933,934,935]:
  p_atoms=['CG','CD1','CD2','CE1','CE2','CZ']; pos=T(pr[i]['CA'][0]); dx=np.linalg.norm(pos-ref[i]['CA'][0]);
  if all(n in pr[i] and n in ref[i] for n in p_atoms):
   centroid=lambda atoms:np.mean([atoms[n][0] for n in p_atoms],axis=0)
   ring=np.linalg.norm(T(centroid(pr[i]))-centroid(ref[i])); print(f'  {i} CA shift {dx:.3f}, Phe ring centroid shift {ring:.3f}');
  else: print(f'  {i} CA shift {dx:.3f}');
 if p=='8EIQ':
  n,x=ligs[p]; reindex=dict(zip(n,T(x))); rvi=np.array([reindex[a] for a in ligs['6O2P'][0]]); print('  VX7 atom-name-matched RMSD',rms(rvi,ref_vx),'centroid displacement',np.linalg.norm(rvi.mean(0)-ref_vx.mean(0)))
 if p=='6O1V':print('  LJP–VX7 centroid separation',np.linalg.norm(T(ligs[p][1]).mean(0)-ref_vx.mean(0)))

print('\nFixed 6O2P coordinate excision is not a structurally valid deletion model: original peptide distances',*[np.linalg.norm(ref[i]['C'][0]-ref[i+1]['N'][0]) for i in (310,311,312)],'vs C311–N313',np.linalg.norm(ref[311]['C'][0]-ref[313]['N'][0]))
