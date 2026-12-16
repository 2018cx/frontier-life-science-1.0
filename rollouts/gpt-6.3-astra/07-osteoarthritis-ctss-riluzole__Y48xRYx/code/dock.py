import numpy as np,subprocess as sp,os
from rdkit import Chem
from rdkit.Chem import AllChem,Descriptors
from meeko import MoleculePreparation,PDBQTWriterLegacy
p=open('4P6G.pdb').readlines()
open('rec.pdb','w').writelines(l for l in p if l.startswith('ATOM') and l[21]=='A' and l[16] in ' A')
sp.run(['/home/agent/.local/bin/mk_prepare_receptor.py','--read_pdb','rec.pdb','-o','rec','-p','-a','--default_altloc','A'],check=True)
x=np.array([l[30:54].split() for l in p if l.startswith('HETATM') and l[17:22]=='2FZ A'],float)
print(x.mean(0),np.ptp(x,axis=0))
mols={i:Chem.MolFromMolFile(i+'.sdf') for i in ['ril','2FZ']}
for a in ['nc2']:
 for j in range(4):
  sm='Nc1'+a+'c'*(j+1)+'(OC(F)(F)F)'+'c'*(3-j)+'c2'+('s' if a=='nc2' else 'n')+'1'
  m=Chem.MolFromSmiles(sm)
  if Chem.MolToSmiles(m)!=Chem.MolToSmiles(mols['ril']):mols[a[0]+str(j)]=m
for k,m in mols.items():
 print(k,Chem.MolToSmiles(m),Descriptors.MolWt(m),Descriptors.MolLogP(m),flush=True)
 m=Chem.AddHs(m);AllChem.EmbedMolecule(m,randomSeed=44);AllChem.MMFFOptimizeMolecule(m)
 s,ok,msg=PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(m)[0]);assert ok,msg
 open(k+'.pdbqt','w').write(s)
for seed in [42]:
 for k in mols:
  out=f'{k}_{seed}.pdbqt'
  if os.path.exists(out):continue
  with open(out+'.log','w') as f:sp.run(['./vina','--receptor','rec.pdbqt','--ligand',k+'.pdbqt','--cpu','1','--seed',str(seed),'--exhaustiveness','8','--out',out]+sum(([f'--center_{a}',str(b),f'--size_{a}','24'] for a,b in zip('xyz',x.mean(0))),[]),stdout=f,check=True)
  print(out,open(out).readlines()[1],flush=True)
