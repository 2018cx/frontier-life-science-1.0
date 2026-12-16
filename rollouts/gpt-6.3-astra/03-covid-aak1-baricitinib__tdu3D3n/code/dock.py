import numpy as np,subprocess as sp,concurrent.futures as cf
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy
jobs=[]
for lig in ['drug','LKB','XIN']:
 m=Chem.AddHs(Chem.MolFromMolFile(lig+'.sdf'));print(lig,Chem.MolToSmiles(Chem.RemoveHs(m)))
 assert AllChem.EmbedMolecule(m,randomSeed=371)==0
 AllChem.MMFFOptimizeMolecule(m)
 s,ok,msg=PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(m)[0]);assert ok,msg
 open(lig+'.pdbqt','w').write(s)
for p,n in [('5L4Q','LKB'),('5TE0','XIN')]:
 lines=[l for l in open(p+'.pdb') if l[21:22]=='A' and l[16] in ' A' and l[76:78].strip()!='H']
 open(p+'rec.pdb','w').writelines(l for l in lines if l.startswith('ATOM'))
 ref=[l for l in lines if l.startswith('HETATM') and l[17:20]==n];open(n+'ref.pdb','w').writelines(ref)
 c=np.mean([list(map(float,l[30:54].split())) for l in ref],0);print(p,len(ref),c,flush=True)
 sp.run(['mk_prepare_receptor.py','--read_pdb',p+'rec.pdb','-o',p,'-p','-a','--default_altloc','A'],check=True)
 for lig in [n,'drug']:
  for seed in [31,82]:jobs.append((p,c,lig,seed))
def run(j):
 p,c,lig,seed=j;name=p+lig+str(seed)
 args=['./vina','--receptor',p+'.pdbqt','--ligand',lig+'.pdbqt','--cpu','2','--seed',str(seed),'--exhaustiveness','4','--max_evals','25000','--out',name+'.pdbqt']
 for a,v in zip('xyz',c):args.extend(['--center_'+a,str(v),'--size_'+a,'24'])
 sp.run(args,stdout=open(name+'.log','w'),check=True)
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(run,jobs))
