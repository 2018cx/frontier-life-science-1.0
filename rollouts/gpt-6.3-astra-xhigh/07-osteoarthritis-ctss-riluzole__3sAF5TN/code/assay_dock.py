"""Test whether noncovalent Vina poses discriminate empirical small enzyme assay responders."""
from pathlib import Path
import os,subprocess
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors as D,AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy
from scipy.stats import mannwhitneyu
root=Path(__file__).resolve().parent;os.chdir(root/'structures');data=pd.read_csv(root/'results/831_control.csv');res=[]
for i,x in data.iterrows():
 m=Chem.MolFromSmiles(x.PUBCHEM_EXT_DATASOURCE_SMILES);ha=m.GetNumHeavyAtoms();cid=int(x.PUBCHEM_CID)
 active=(x.mid>=50) and (x.low<20) and (x.high>=50);weak=(abs(x.high)<15 and abs(x.mid)<15 and abs(x.low)<15)
 if not (active or weak) or not 13<=ha<=22 or Chem.GetFormalCharge(m)!=0 or len(Chem.GetMolFrags(m))>1:continue
 name=f'c_{cid}';fn=Path(name+'_out.pdbqt');mh=Chem.AddHs(m);params=AllChem.ETKDGv3();params.randomSeed=327
 assert AllChem.EmbedMolecule(mh,params)==0;AllChem.MMFFOptimizeMolecule(mh,maxIters=1000);setup=MoleculePreparation().prepare(mh)[0];text,ok,info=PDBQTWriterLegacy.write_string(setup);assert ok,info;Path(name+'.pdbqt').write_text(text)
 args=f'--receptor ctss.pdbqt --ligand {name}.pdbqt --center_x 29.53 --center_y -19.73 --center_z 17.16 --size_x 24 --size_y 24 --size_z 24 --cpu 2 --scoring vina --seed 17 --exhaustiveness 8 --num_modes 9 --out {fn} --verbosity 0'.split()
 if not fn.exists():subprocess.run([str(root/'tools/vina')]+args,check=True,stdout=subprocess.PIPE)
 score=float(next(l for l in fn.read_text().splitlines() if l.startswith('REMARK VINA RESULT')).split()[3]);res.append(dict(cid=cid,HA=ha,MW=D.MolWt(m),logP=D.MolLogP(m),active=active,score=score,mid=x.mid,high=x.high));print(name,score,flush=True)
a=pd.DataFrame(res);a.to_csv(root/'results/assay_dock.csv',index=False);print(a.groupby('active').agg({'score':['size','median','min','max'],'HA':['mean','median']}));print('responders',a[a.active].round(3).to_string(index=False));print('unresponsive as favorable as riluzole',sum((~a.active)&(a.score<=-6.168)))
