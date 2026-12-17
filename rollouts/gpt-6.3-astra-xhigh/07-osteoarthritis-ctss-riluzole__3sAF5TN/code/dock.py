from pathlib import Path
import os,subprocess,sys,json
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors as D,AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy,PDBQTMolecule,RDKitMolCreate
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
root=Path(__file__).resolve().parent
p=root/'structures';os.chdir(p)
prot=PDBParser(QUIET=True).get_structure('x','4P6G.pdb')[0]['A']
ref=Chem.SDMolSupplier('2FZ_native_pose.sdf')[0]
ril=Chem.SDMolSupplier('riluzole_3d.sdf')[0]
print('pubchem',ril.GetProp('_Name'),Chem.MolToSmiles(ril))
lig=prot['H_2FZ',301,' ']
xyz=np.array([a.coord for a in lig]);assert np.max(cdist(xyz,ref.GetConformer().GetPositions()).min(1))<0.01
unip=json.load(open(root/'data/P25774.json'))
cat=[x['location']['start']['value']-114 for x in unip['features'] if x['type']=='Active site']
print('P25774 offset=114',[(n,prot[n].resname,unip['sequence']['value'][n+113]) for n in cat]);print('ref centroid',xyz.mean(0))
def geometry(pos):
 d={r.resname+str(r.id[1]):cdist(pos,[a.coord for a in r]).min() for r in prot if r.id[0]==' '}
 key=[k for k,v in d.items() if v<4]
 return dict(CysSG=cdist(pos,[prot[25]['SG'].coord]).min(),HisN=cdist(pos,[prot[164][a].coord for a in ['ND1','NE2']]).min(),Asn= d['ASN184'],contact4=' '.join(key),within2ofref=int((cdist(pos,xyz).min(1)<2).sum()))
print('2FZ crystal',geometry(xyz))
print('dropped residues-to-ligand',[(n,cdist(xyz,[a.coord for a in prot[n]]).min()) for n in (98,104,218)])
analogs={}
for suffix in ('s1','o1'):
 for arm in ('OC(F)(F)F','C(F)(F)F'):
  for pos in range(4):
   ring=['c']*4;ring[pos]+='('+arm+')';s='Nc1nc2'+''.join(ring)+'c2'+suffix
   m=Chem.MolFromSmiles(s)
   if Chem.MolToSmiles(m)!=Chem.MolToSmiles(ril):analogs[f'{suffix[0]}_{arm[0]}_{pos}']=m
for i,s in enumerate(['Nc1ccc(SC(F)(F)F)cc1C#N','Nc1cc(SC(F)(F)F)ccc1C#N','Nc1ccc(C#N)cc1SC(F)(F)F','Nc1ccc(-c2ccc(F)cc2)nc1F','Nc1nc(F)ccc1-c1ccc(F)cc1','Nc1ccc(-c2nccc(F)c2)cc1F']):analogs['alt'+str(i)]=Chem.MolFromSmiles(s)
def prep(m,name):
 m=Chem.AddHs(m);m.RemoveAllConformers();params=AllChem.ETKDGv3();params.randomSeed=327
 assert AllChem.EmbedMolecule(m,params)==0
 AllChem.MMFFOptimizeMolecule(m,maxIters=1000)
 setup=MoleculePreparation().prepare(m)[0];text,ok,info=PDBQTWriterLegacy.write_string(setup);assert ok,info
 Path(name+'.pdbqt').write_text(text)
ligands={'2FZ_new':ref,'riluzole':ril,**analogs}
props=[]
for name,m in ligands.items():
 if name!='riluzole':prep(m,name)
 props.append(dict(name=name,smiles=Chem.MolToSmiles(m),MW=D.MolWt(m),logP=D.MolLogP(m),HA=D.HeavyAtomCount(m),HBD=D.NumHDonors(m),HBA=D.NumHAcceptors(m),RB=D.NumRotatableBonds(m)))
props=pd.DataFrame(props);assert props.smiles.is_unique;print(props.to_string(index=False));props.to_csv(root/'results/ligands.csv',index=False)
def measure(name,seed,fn,score):
 m=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(fn.read_text()))[0]);assert Chem.MolToSmiles(m)==Chem.MolToSmiles(ligands[name]);r=[]
 energies=[float(l.split()[3]) for l in fn.read_text().splitlines() if l.startswith('REMARK VINA RESULT')]
 for i,c in enumerate(m.GetConformers()):
  pos=c.GetPositions();rmsd=np.nan
  if name=='2FZ_new':
   rmsd=min(np.mean(((pos-ref.GetConformer().GetPositions()[list(match)])**2).sum(1))**.5 for match in ref.GetSubstructMatches(m,uniquify=False))
  r.append(dict(name=name,seed=seed,score=score,rank=i+1,energy=energies[i],nativeRMSD=rmsd,**geometry(pos)))
 return r
rows=[]
for score,seed,names in [('vina',17,ligands),('vina',43,ligands),('vina',91,['riluzole','2FZ_new']),('vinardo',17,ligands)]:
 for name in names:
  fn=Path(f'{name}_{score}_{seed}_out.pdbqt');exh=32 if name=='2FZ_new' else 8
  args=f'--receptor ctss.pdbqt --ligand {name}.pdbqt --center_x 29.53 --center_y -19.73 --center_z 17.16 --size_x 24 --size_y 24 --size_z 24 --cpu 2 --scoring {score} --seed {seed} --exhaustiveness {exh} --num_modes 9 --out {fn} --verbosity 0'.split()
  if not fn.exists():subprocess.run([str(root/'tools/vina')]+args,check=True)
  records=measure(name,seed,fn,score);rows+=records;print(records[0] if name in ['riluzole','2FZ_new'] else [name,records[0]['energy']],flush=True)
  pd.DataFrame(rows).to_csv(root/'results/docking.csv',index=False)
