from pathlib import Path
import gemmi,numpy as np,json,pandas as pd
from Bio.SeqUtils import seq1
ROOT=Path('/app')
# At author-P30613-numbered residue 384, 2VGG is an explicit sequence-verified M substitution.
def load(pid):
 s=gemmi.read_structure(f'{ROOT}/data/raw/rcsb/{pid}.cif.gz');return s
mp={}
for p in ['2VGB','2VGG','2VGF']:
 s=load(p);mp[p]={r.seqid.num:r for r in s[0]['A'] if r.seqid.num<580}
 print(p,'384',mp[p].get(384).name if mp[p].get(384) else 'missing','486',mp[p].get(486).name if mp[p].get(486) else 'missing','ligands',[(ch.name,r.name,r.seqid.num) for ch in s[0] for r in ch if r.name in ['PGA','MN','K']])
# Kabsch on common CAs: full model polymorphism overall crystal contact differences modest, no claim of functional significance.
wt=mp['2VGB'];mut=mp['2VGG'];shared=sorted(set(wt)&set(mut))
a=[];b=[]
for p in shared:
 if p==384:continue
 a0=wt[p].find_atom('CA','*');b0=mut[p].find_atom('CA','*')
 if a0 and b0 and wt[p].name==mut[p].name:
  a.append([a0.pos.x,a0.pos.y,a0.pos.z]);b.append([b0.pos.x,b0.pos.y,b0.pos.z])
a=np.array(a);b=np.array(b);ac=a.mean(0);bc=b.mean(0);U,S,V=np.linalg.svd((b-bc).T@(a-ac));R=U@V
if np.linalg.det(R)<0:U[:,-1]*=-1;R=U@V
rms=np.sqrt(np.mean(np.sum(((b-bc)@R+ac-a)**2,axis=1)))
print('T384M shared CA alignment',len(a),'RMSD',rms)
print('Caution: crystals and external experimental kinetics are not a functional assay. Conservative conclusion here is solved sequence identity, not pathogenicity.')
