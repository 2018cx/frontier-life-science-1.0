# Chlorphenamine built from its systematic name (2-[(4-chlorophenyl)(2-pyridyl)methyl]-N,N-dimethylethanamine).
# NOTE: structure was not checked against PubChem because outbound HTTPS failed (see logs/netprobe.log).
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
import json
smi = "CN(C)CCc1ccc(Cl)cc1C(c2ccccn2)"
m = Chem.MolFromSmiles(smi)
assert m is not None
m = rdMolStandardize.ChargeParent(m)
props = dict(smiles=Chem.MolToSmiles(m), formula=rdMolDescriptors.CalcMolFormula(m),
    heavy_atoms=m.GetNumHeavyAtoms(), mw=Descriptors.MolWt(m), xlogp3=Crippen.MolLogP(m),
    tpsa=rdMolDescriptors.CalcTPSA(m), molmr=Crippen.MolMR(m), hbd=Lipinski.NumHDonors(m), hba=Lipinski.NumHAcceptors(m),
    rotb=Lipinski.NumRotatableBonds(m), aromatic_rings=rdMolDescriptors.CalcNumAromaticRings(m),
    formal_charge=Chem.GetFormalCharge(m))
# basic centre: tertiary aliphatic amine N (dimethylaminoethyl); pyridine N is weakly basic
n_idx = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=="N"]
print(json.dumps(props, indent=1)); print("N atoms:", [(i, m.GetAtomWithIdx(i).GetIsAromatic(), m.GetAtomWithIdx(i).GetDegree()) for i in n_idx])
Chem.MolToMolFile(m, "/app/analysis/chlorphenamine.mol")
