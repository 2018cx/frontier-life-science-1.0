import numpy as np,subprocess as sp,os
x=np.array([l[30:54].split() for l in open('4P6G.pdb') if l.startswith('HETATM') and l[17:22]=='2FZ A'],float)
for seed in [17,71,91]:
 for k in ['ril','n0','n1','n3']:
  out=f'{k}_{seed}.pdbqt'
  if os.path.exists(out):continue
  with open(out+'.log','w') as f:sp.run(['./vina','--receptor','rec.pdbqt','--ligand',k+'.pdbqt','--cpu','1','--seed',str(seed),'--exhaustiveness','2','--out',out]+sum(([f'--center_{a}',str(b),f'--size_{a}','24'] for a,b in zip('xyz',x.mean(0))),[]),stdout=f,check=True)
  print(out,open(out).readlines()[1],flush=True)
