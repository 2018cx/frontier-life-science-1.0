from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, AllChem, DataStructs
import json
files={'omeprazole':'/app/analysis/omeprazole_4594.sdf','vonoprazan':'/app/analysis/vonoprazan_15981397.sdf','sch28080':'/app/analysis/sch28080_108137.sdf'}
mols={k:Chem.MolFromMolFile(v,removeHs=False) for k,v in files.items()}
res={}
for k,m in mols.items():
    f=AllChem.GetMorganFingerprintAsBitVect(m,2,2048)
    res[k]={'formula':rdMolDescriptors.CalcMolFormula(m),'mw':round(Descriptors.MolWt(m),2),'tpsa':round(Descriptors.TPSA(m),2),'logp':round(Descriptors.MolLogP(m),2),'hbd':rdMolDescriptors.CalcNumHBD(m),'hba':rdMolDescriptors.CalcNumHBA(m),'rings':rdMolDescriptors.CalcNumRings(m),'aromatic_rings':rdMolDescriptors.CalcNumAromaticRings(m),'neutral_aromatic_N':m.GetSubstructMatches(Chem.MolFromSmarts('[n;+0;H0]')), 'fp':f}
for k in ['omeprazole','vonoprazan','sch28080']:
    res[k]['neutral_aromatic_N']=len(res[k]['neutral_aromatic_N'])
ome=res['omeprazole'].pop('fp')
out={'properties':res,'tanimoto_to_omeprazole':{}}
for k in ['vonoprazan','sch28080']:
    fp=res[k].pop('fp');out['tanimoto_to_omeprazole'][k]=round(DataStructs.TanimotoSimilarity(ome,fp),3)
json.dump(out,open('/app/analysis/chemistry_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
