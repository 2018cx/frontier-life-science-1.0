'''Exact sequence homolog controls from deposited sequences; coordinates under same directional alignment.'''
from pathlib import Path
import json,gemmi,numpy as np,pandas as pd
from Bio.Align import PairwiseAligner
R=Path('/app');a=PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-.5;a.open_gap_score=-8;a.extend_gap_score=-.2
sets={'TYK2':('6NZP','A'),'JAK1':('4L00','A'),'JAK2':('4FVP','A')}
seq={}; resmap={}
for g,(p,ch) in sets.items():
 seq[g]=json.load(open(R/'data/raw'/f'{p}_polymer.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
 resmap[g]=json.load(open(R/'data/raw'/f'{p}_{ch}_entitymap.json'))
 print(g,len(seq[g]),len(resmap[g]))
 alignment=[]; coords={}
 for g,(p,ch) in sets.items():
  st=gemmi.read_structure(str(R/'data/raw'/f'{p}.cif'));c=st[0][ch]
  coords[g]={r.seqid.num:r for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid()}
for g in ['JAK1','JAK2']:
 a=next(iter(PairwiseAligner().align(seq['TYK2'],seq['JAK1']))) if False else None
 al=PairwiseAligner();al.mode='local';al.match_score=2;al.mismatch_score=-.5;al.open_gap_score=-8;al.extend_gap_score=-.2
 o=next(iter(al.align(seq['TYK2'][22:],seq[g])));pairs=[]
 for k in range(len(o.aligned[0])):
  ta,tb=o.aligned[0,k];qa,qb=o.aligned[1,k]
  for i,j in zip(range(ta,tb),range(qa,qb)):
   rt=int(resmap['TYK2'][22+i]);rg=int(resmap[g][j]);same=seq['TYK2'][22+i]==seq[g][j];pairs.append({'family':g,'tyk2_entity_index':22+i,'other_entity_index':j,'tyk2_residue':rt,'other_residue':rg,'identity':same,'tyk2_aa':seq['TYK2'][22+i],'other_aa':seq[g][j]})
 df=pd.DataFrame(pairs);df.to_csv(R/'analysis/tables'/f'alignment_TYK2_{g}.tsv',sep='\t',index=False)
 print('IDENTITY TYK2',g,'length',len(df),'identical',df.identity.sum(),'fraction',df.identity.mean(), 'ref ranges',df.tyk2_residue.min(),df.tyk2_residue.max(),df.other_residue.min(),df.other_residue.max())
 # Build subset superposition with common CA atoms for reference only, no imputed pocket conservation.
 A=gemmi.read_structure(str(R/'data/raw/6NZP.cif')).clone();B=gemmi.read_structure(str(R/'data/raw'/('4L00.cif' if g=='JAK1' else '4FVP.cif'))).clone()
 aa=[];bb=[]
 for row in pairs:
  if row['tyk2_residue'] in coords['TYK2'] and row['other_residue'] in coords[g]:
   ca1=coords['TYK2'][row['tyk2_residue']].find_atom('CA', '*');ca2=coords[g][row['other_residue']].find_atom('CA','*')
   if ca1 and ca2:aa.append(ca1.pos);bb.append(ca2.pos)
 print('mapped coordinates',g,len(aa))
 # Kabsch direct coordinates, compute rather than infer alignment result
 x=np.array([p.tolist() for p in aa]); y=np.array([p.tolist() for p in bb]);xc=x-x.mean(0);yc=y-y.mean(0);u,s,v=np.linalg.svd(yc.T@xc);d=np.sign(np.linalg.det(v.T@u.T));rot=np.diag([1,1,d])@v.T@u.T;rms=np.sqrt(np.mean(np.sum((xc-(yc@rot).mean(axis=0)-x.mean(0)+y.mean(0))**2,axis=1)))
 print('JAK RMSD improperly transformed?',g,len(x),rms)
 # correct Kabsch rotation y R = x, proper orientation
 u,s,v=np.linalg.svd(yc.T@xc);rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;pred=yc@rot+x.mean(0);print('proper mapped CA RMSD',np.sqrt(np.mean(np.sum((pred-xc)**2,axis=1))))
