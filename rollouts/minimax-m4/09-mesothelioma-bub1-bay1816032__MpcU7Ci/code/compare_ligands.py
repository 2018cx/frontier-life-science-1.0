from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi
import json,re
pub=Chem.MolFromMolFile('/app/analysis/118958833.out') if False else None
# locate pubchem sdf saved earlier
import glob,os
print(glob.glob('/app/analysis/*118958833*'))
for f in glob.glob('/app/analysis/*118958833*'):
 try:
  m=Chem.MolFromMolFile(f,removeHs=False)
  print(f,m is not None, m.GetNumAtoms() if m else None)
  if m: pub=m
 except Exception as e: print(e)
cvq=Chem.MolFromMolFile('/app/analysis/CVQ_ideal.sdf',removeHs=False)
print('cvq',cvq.GetNumAtoms(),cvq.GetNumBonds())
for name,m in [('pubchem',pub),('pdb_cvq',cvq)]:
 if m is None: continue
 mh=Chem.RemoveHs(m)
 print(name,'formula',rdMolDescriptors.CalcMolFormula(mh),'MW',Descriptors.MolWt(mh),'canonical',Chem.MolToSmiles(mh,isomericSmiles=True),'inchi',inchi.MolToInchi(mh),'inchikey',inchi.MolToInchiKey(mh))
# compare heavy atom graph
if pub and cvq:
 a=Chem.RemoveHs(pub); b=Chem.RemoveHs(cvq)
 print('same canonical',Chem.MolToSmiles(a)==Chem.MolToSmiles(b))
 print('substruct pub in cvq',a.HasSubstructMatch(b),'cvq in pub',b.HasSubstructMatch(a))
 # formula counts
 from collections import Counter
 print(Counter(x.GetSymbol() for x in a.GetAtoms()),Counter(x.GetSymbol() for x in b.GetAtoms()))
