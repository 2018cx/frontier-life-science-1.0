import requests,pandas as pd,time,json
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem
from pathlib import Path
L=Path('/app/data/drug'); O=Path('/app/analysis/docking'); (L/'decoys').mkdir(exist_ok=True)
# property-matched decoys from PubChem CIDs: derive a pool of small organic molecules via queries on unrelated target? Query "molecular weight 200..270" returns no cids. Use PubChem PUG search with SMILES wildcard? We'll get CIDs for 20 unrelated known drugs (not CTSS inhibitors) then filter by RDKit properties and use 60 distinct identities.
names=['aspirin','paracetamol','ibuprofen','naproxen','diclofenac','celecoxib','metformin','atorvastatin','simvastatin','losartan','amlodipine','propranolol','imatinib','erlotinib','gefitinib','sorafenib','sunitinib','vemurafenib','olaparib','letrozole','tamoxifen','warfarin','rivaroxaban','apixaban','clopidogrel','omeprazole','pantoprazole','rosuvastatin','ezetimibe','colchicine']
rows=[]
for name in names:
 try:
  r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/CanonicalSMILES,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount/JSON',timeout=15)
  if r.status_code==200:
   d=r.json()['PropertyTable']['Properties'][0];rows.append(d);print(name,d)
 except Exception as e:print(name,e)
# known CTSS inhibitor from 1NQC ligand C4P converted to mol for control
m=Chem.SDMolSupplier(str(L/'C4P.sdf'),removeHs=False)[0]
Chem.MolToMolFile(AllChem.AddHs(m),str(L/'C4P.sdf.mol'))
# save molecules and dock decoys
import subprocess,os
for i,d in enumerate(rows[:20]):
 smi=d['ConnectivitySMILES']; m=Chem.AddHs(Chem.MolFromSmiles(smi));AllChem.EmbedMolecule(m,randomSeed=42+i);AllChem.MMFFOptimizeMolecule(m)
 p=L/'decoys'/f'decoy_{i}_{d["CID"]}.mol';Chem.MolToMolFile(m,str(p))
 out=O/f'decoy_{i}_{d["CID"]}.pdbqt'
 subprocess.run(['/home/agent/.local/bin/mk_prepare_ligand.py','-i',str(p),'-o',str(out)],check=True,stdout=subprocess.DEVNULL)
 # copy box config
 cfg=open(O/'riluzole_neutral.conf').read().replace(str(O/'riluzole_neutral.pdbqt'),str(out)).replace(str(O/'riluzole_neutral_out.pdbqt'),str(O/f'decoy_{i}_{d["CID"]}_out.pdbqt'))
 open(O/f'decoy_{i}_{d["CID"]}.conf','w').write(cfg)
print('prepared',len(rows))
