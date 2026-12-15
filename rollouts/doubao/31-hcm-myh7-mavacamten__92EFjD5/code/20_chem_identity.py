from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, AllChem
m=Chem.MolFromMolFile("/app/data/pubchem/mavacamten_3d.sdf",removeHs=False)
mh=Chem.AddHs(m) if m.GetNumAtoms()<20 else m
print("atoms:",m.GetNumAtoms(),"| formula:",rdMolDescriptors.CalcMolFormula(m))
print("MW exact: %.3f | TPSA: %.1f | HBD: %d HBA: %d | LogP: %.2f | rotBonds: %d"%(
 Descriptors.ExactMolWt(m),rdMolDescriptors.CalcTPSA(m),rdMolDescriptors.CalcNumHBD(m),
 rdMolDescriptors.CalcNumHBA(m),Descriptors.MolLogP(m),rdMolDescriptors.CalcNumRotatableBonds(m)))
print("canonical SMILES:",Chem.MolToSmiles(Chem.RemoveHs(m)))
print("chiral centers:",Chem.FindMolChiralCenters(Chem.RemoveHs(m),includeUnassigned=False))
# PDB XB2 formula as declared in mmCIF
import re
txt=open("/app/data/rcsb/8QYR.cif").read()
row=[l for l in txt.splitlines() if re.match(r"^XB2 ",l)]
print("PDB 8QYR chem_comp row:",row)
# stereochem sanity: S configuration expected
