import requests,json,time,os
from rdkit import Chem
from rdkit.Chem import AllChem,DataStructs
records=json.load(open('/app/analysis/outputs/gls_structure_components.json'))
ignore={'HOH','SO4','CL','NA','GOL','DOD','K','ZN','MG','EDO','PO4','ACT','PEG'}
comps=sorted({x for r in records for x in r['components'] if x not in ignore})
cr=Chem.MolFromMolBlock(open('/app/data/crizotinib.sdf').read())
fp=AllChem.GetMorganFingerprintAsBitVect(cr,2,nBits=2048)
out=[]
def desc(ref):
 m=Chem.MolFromSmiles(ref['data']['Item']['SMILES']['Value']) if 'SMILES' in ref['data']['Item'] else None
 # new RCSB API fields can be parsed from JSON if returned as descriptor object
 if m:
  sim=DataStructs.TanimotoSimilarity(fp,AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048))
  return {'inchi':Chem.MolToInchi(m),'inchikey':Chem.MolToInchiKey(m),'similarity':sim}
 return {}
for comp in comps:
 u=f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}'
 r=requests.get(u,timeout=90)
 if r.status_code==200:
  d=r.json();
  # Deposited chemical component includes exact chemical descriptors.
  descriptors=d.get('rcsb_chem_comp_descriptor',{});sm=descriptors.get('SMILES_stereo') or descriptors.get('SMILES')
  m=Chem.MolFromSmiles(sm) if sm else None
  rec={'component':comp,'name':d.get('chem_comp',{}).get('name'),'source_structures':[r['pdb'] for r in records if comp in r['components']],'smiles':sm}
  if m:
   rec.update({'inchi':Chem.MolToInchi(m),'inchikey':Chem.MolToInchiKey(m),'tanimoto':DataStructs.TanimotoSimilarity(fp,AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048))})
  print(rec,flush=True);out.append(rec)
 else:print(comp,r.status_code,r.text[:200],flush=True)
json.dump(out,open('/app/analysis/outputs/GLS_ligand_chemical_comparison.json','w'),indent=2)
