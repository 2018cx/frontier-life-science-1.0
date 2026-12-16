"""Omeprazole: identity, descriptors, substructure audit, electrophile model (RDKit)."""
import json, numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, AllChem
from rdkit.Chem import rdFingerprintGenerator

SMI = "CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC"   # PubChem CID 4594 canonical SMILES
m = Chem.MolFromSmiles(SMI)
print("SMILES:", Chem.MolToSmiles(m))
print("formula:", rdMolDescriptors.CalcMolFormula(m), "MW %.2f" % Descriptors.MolWt(m),
      "exact mass %.5f" % rdMolDescriptors.CalcExactMolWt(m))
print("InChIKey:", Chem.MolToInchiKey(m))
print("PubChem record: CID 4594, C17H19N3O3S, MW 345.4, exact 345.11471265, InChIKey SUBDBMMJDZJVOS-UHFFFAOYSA-N")
assert rdMolDescriptors.CalcMolFormula(m)=="C17H19N3O3S"
assert abs(rdMolDescriptors.CalcExactMolWt(m)-345.11471)<1e-4
assert Chem.MolToInchiKey(m)=="SUBDBMMJDZJVOS-UHFFFAOYSA-N"
print("-> identity check PASSED (formula, exact mass, InChIKey all match the PubChem record)")

print("\ndescriptors:")
print("  cLogP (Crippen) = %.2f" % Crippen.MolLogP(m))
print("  TPSA = %.1f A^2" % rdMolDescriptors.CalcTPSA(m))
print("  HBD = %d  HBA = %d  rotatable bonds = %d  rings = %d" % (rdMolDescriptors.CalcNumHBD(m),
      rdMolDescriptors.CalcNumHBA(m), rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m)))
print("  formal charge = %d ; heavy atoms = %d" % (Chem.GetFormalCharge(m), m.GetNumHeavyAtoms()))

# substructure audit
pats = {
 "sulfoxide S(=O) bonded to two carbons": "[#16X3](=[OX1])([#6])[#6]",
 "pyridine ring N": "[nX2r6]",
 "benzimidazole (fused bicyclic with two N)": "c1ccc2[nH]cnc2c1",
 "2-substituted benzimidazole with S at C2": "[#16]-c1nc2ccccc2[nH]1",
 "pyridylmethyl group": "[#6]-[CH2]-[#16]",
 "methoxy aryl ether": "[$(c[OX2][CH3])]",
}
for name, sm in pats.items():
    q = Chem.MolFromSmarts(sm)
    hits = m.GetSubstructMatches(q)
    print(f"  {name}: {len(hits)} match(es)")
# identify the sulfoxide S atom and its neighbours
s = [a for a in m.GetAtoms() if a.GetSymbol()=="S"][0]
print("  sulfoxide S idx", s.GetIdx(), "degree", s.GetDegree(), "hyb", s.GetHybridization(),
      "neighbours:", [(n.GetSymbol(), n.GetIdx()) for n in s.GetNeighbors()])
AllChem.ComputeGasteigerCharges(m)
ch = {a.GetIdx(): float(a.GetDoubleProp("_GasteigerCharge")) for a in m.GetAtoms()}
N = [(a.GetIdx(), a.GetSymbol(), a.GetIsAromatic(), a.GetTotalNumHs(), ch[a.GetIdx()]) for a in m.GetAtoms() if a.GetSymbol()=="N"]
print("  nitrogen atoms (idx, aromatic?, nH, Gasteiger charge):")
for n in N: print("    ", n)
print("  -> most negative Gasteiger charge among N:", min(N, key=lambda x: x[4]))
print("  sulfoxide S Gasteiger charge: %.3f (electrophilic centre)" % ch[s.GetIdx()])
o = [a for a in m.GetAtoms() if a.GetSymbol()=="O" and a.GetIdx() in [n.GetIdx() for n in s.GetNeighbors()]]
print("  sulfoxide O charge: %.3f" % ch[o[0].GetIdx()])

# --- the electrophile that carries the C2-S bond into the adduct ---
frag_smiles = "COc1ccc2[nH]c(S)nc2c1"      # 5-methoxy-1H-benzimidazole-2-thiol (the part retained in the adduct)
frag = Chem.MolFromSmiles(frag_smiles)
print("\nretained moiety (the group that ends up on the pump):", Chem.MolToSmiles(frag),
      rdMolDescriptors.CalcMolFormula(frag), "MW %.1f" % Descriptors.MolWt(frag))
elec = Chem.MolFromSmiles("COc1ccc2[nH]c(SO)nc2c1")   # sulfenic acid form (R-S-OH)
print("model electrophile (sulfenic acid):", Chem.MolToSmiles(elec), rdMolDescriptors.CalcMolFormula(elec))
# reaction: R-SOH + HS-CH2-AA -> R-S-S-CH2-AA + H2O
rxn = AllChem.ReactionFromSmarts("[C:1][S:2][OH].[S:3][H]>>[C:1][S:2][S:3]")
cys = Chem.MolFromSmiles("N[C@@H](CS)C(=O)O")
prods = rxn.RunReactants((elec, cys))
print("reaction products:", [Chem.MolToSmiles(p[0]) for p in prods])
prod = prods[0][0]
print("adduct SMILES:", Chem.MolToSmiles(prod), rdMolDescriptors.CalcMolFormula(prod),
      "| contains S-S bond:", prod.HasSubstructMatch(Chem.MolFromSmarts("[#16]-[#16]")))
Chem.MolToMolFile(prod, "omeprazole_cys_adduct.mol")
json.dump(dict(smiles=SMI, formula=rdMolDescriptors.CalcMolFormula(m), mw=Descriptors.MolWt(m),
               clogp=Crippen.MolLogP(m), tpsa=rdMolDescriptors.CalcTPSA(m),
               adduct=Chem.MolToSmiles(prod), frag=frag_smiles), open("omeprazole_chem.json","w"), indent=1)
