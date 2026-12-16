from Bio.PDB import PDBParser,Structure,Model,Chain,Residue,Atom,PDBIO
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Data import IUPACData
import numpy as np
p=PDBParser(QUIET=True)
def resseqs(chain):
 return [r for r in chain if r.id[0]==' ']
def kabsch(A,B):
 ac=A.mean(0);bc=B.mean(0);U,S,Vt=np.linalg.svd((A-ac).T@(B-bc));R=Vt.T@U.T
 if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
 return R,bc-R@ac
def map_chain(cry,af):
 # global sequence alignment
 def aa(r):return IUPACData.protein_letters_3to1.get(r.resname.capitalize(),'X')
 s1=''.join(map(aa,cry));s2=''.join(map(aa,af));al=Align.PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5;al.mode='global';a=al.align(s1,s2)[0]; pairs=[]
 for (a1,b1),(a2,b2) in zip(a.aligned[0],a.aligned[1]):
  for k in range(b1-a1):pairs.append((a1+k,a2+k))
 X=np.array([cry[i]['CA'].coord for i,j in pairs]);Y=np.array([af[j]['CA'].coord for i,j in pairs]);ids=np.arange(len(pairs))
 for cut in [8,6,5,4.5,4]:
  R,t=kabsch(X[ids],Y[ids]);d=np.linalg.norm((X@R.T+t)-Y,axis=1);ids=np.where(d<cut)[0]
 R,t=kabsch(X[ids],Y[ids]);d=np.linalg.norm((X@R.T+t)-Y,axis=1)
 return dict(pairs),R,t,float(np.sqrt(np.mean(d[ids]**2))),len(ids)
def patch(cry_path,af_path,out_path):
 c0=p.get_structure('cry',cry_path)[0]['A'];af0=p.get_structure('af',af_path)[0]['A'];cr=resseqs(c0);ar=resseqs(af0);mp,R,t,rms,nmap=map_chain(cr,ar)
 print(out_path,'aligned',nmap,'rmsd',rms)
 S=Structure.Structure('s');M=Model.Model(0);C=Chain.Chain('A');S.add(M);M.add(C);serial=1
 for i,r in enumerate(cr):
  j=mp.get(i)
  if j is None:continue
  nr=Residue.Residue((' ',r.id[1],r.id[2]),r.resname,' ')
  have={a.name:np.array(a.coord) for a in r if a.element!='H' and a.altloc in (' ','A')}
  afr=ar[j];afheavy={a.name:((np.array(a.coord)-t)@R,a.element) for a in afr if a.element!='H'}
  names=list(have)
  for n in afheavy:
   if n not in have and n not in names:names.append(n)
  for n in names:
   if n in have:xyz=have[n];el=next(a.element for a in r if a.name==n and a.element!='H' and a.altloc in (' ','A'))
   else:xyz,el=afheavy[n]
   atom=Atom.Atom(n,xyz,1.0,1.0,' ',n,serial,el);serial+=1;nr.add(atom)
  C.add(nr)
 io=PDBIO();io.set_structure(S);io.save(out_path)
for cry,af,out in [('4WSQ','AF-Q2M2I8','4WSQ_AAK1_patched'),('6WTO','AF-O60674','6WTO_JAK2_patched'),('4W9X','AF-Q9NSY1','4W9X_BMP2K_patched')]:
 patch(f'/app/analysis/data/{cry}.pdb',f'/app/analysis/data/{af}.pdb',f'/app/analysis/data/{out}.pdb')
