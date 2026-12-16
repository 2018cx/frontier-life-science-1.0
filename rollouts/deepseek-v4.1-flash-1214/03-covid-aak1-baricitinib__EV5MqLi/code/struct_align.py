from Bio.PDB import PDBParser
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Data import IUPACData
import numpy as np, json
parser=PDBParser(QUIET=True)
def chain_info(pdb,ch):
 c=parser.get_structure('x',pdb)[0][ch];res=[r for r in c if r.id[0]==' ' and 'CA' in r]
 return res,np.array([r['CA'].coord for r in res])
def align_res(pdb1,ch1,pdb2,ch2):
 r1,x1=chain_info(pdb1,ch1);r2,x2=chain_info(pdb2,ch2);s1=''.join(IUPACData.protein_letters_3to1.get(r.resname.capitalize(),'X') for r in r1);s2=''.join(IUPACData.protein_letters_3to1.get(r.resname.capitalize(),'X') for r in r2)
 al=Align.PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM45');al.open_gap_score=-10;al.extend_gap_score=-0.5;al.mode='global'
 a=al.align(s1,s2)[0]; pairs=[]
 # aligned blocks: rows strings with '-' 
 blocks=a.aligned
 for (as1,ae1),(as2,ae2) in zip(blocks[0],blocks[1]):
  for k in range(ae1-as1): pairs.append((as1+k,as2+k))
 return r1,r2,s1,s2,a,pairs
pairs_by={}
for name,p1,c1,p2,c2 in [('AAK1_JAK2','/app/analysis/data/4WSQ.pdb','A','/app/analysis/data/6WTO.pdb','A'),('AAK1_BMP2K','/app/analysis/data/4WSQ.pdb','A','/app/analysis/data/4W9X.pdb','A')]:
 r1,r2,s1,s2,a,pairs=align_res(p1,c1,p2,c2); X=np.array([r1[i]['CA'].coord for i,j in pairs]);Y=np.array([r2[j]['CA'].coord for i,j in pairs])
 # iterative Kabsch using sequence-aligned pairs then geometric inliers
 def kabsch(A,B):
  ac=A.mean(0);bc=B.mean(0);U,S,Vt=np.linalg.svd((A-ac).T@(B-bc));R=Vt.T@U.T
  if np.linalg.det(R)<0: Vt[-1]*=-1;R=Vt.T@U.T
  return R,bc-R@ac
 ids=np.arange(len(pairs))
 for cutoff in [8,6,5,4.5]:
  R,t=kabsch(X[ids],Y[ids]);d=np.linalg.norm((X@R.T+t)-Y,axis=1);ids=np.where(d<cutoff)[0]
 R,t=kabsch(X[ids],Y[ids]);d=np.linalg.norm((X@R.T+t)-Y,axis=1)
 rms=float(np.sqrt(np.mean(d[ids]**2)))
 mapping=[(r1[i].resname+str(r1[i].id[1]),r2[j].resname+str(r2[j].id[1]),float(d[k])) for k,(i,j) in enumerate(pairs) if k in set(ids.tolist())]
 print(name,'initial pairs',len(pairs),'refined',len(ids),'rmsd',rms,'coverage',r1[int(ids[0])].id[1] if len(ids) else None)
 print('anchor mappings',[(a,b,round(dd,2)) for a,b,dd in mapping if a in ['LYS74','GLU180','ASN181','LEU183','ASP194']])
 pairs_by[name]={'rmsd_refined':rms,'n_refined_pairs':len(ids),'n_seq_pairs':len(pairs),'mapping':[[str(a),str(b),float(dd)] for a,b,dd in mapping],'transform':{'R':R.tolist(),'t':t.tolist()},'all_pairs':[(str(s1[i]),int(i),str(s2[j]),int(j)) for i,j in pairs]}
open('/app/analysis/results/struct_align.json','w').write(json.dumps(pairs_by,indent=2))
