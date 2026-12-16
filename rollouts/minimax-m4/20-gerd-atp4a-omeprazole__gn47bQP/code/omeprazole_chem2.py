"""Build the electrophile/adduct by fragmenting omeprazole itself (no hand-written SMILES)."""
import json
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from rdkit.DataStructs import TanimotoSimilarity

m = Chem.MolFromSmiles("CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC")
s = [a for a in m.GetAtoms() if a.GetSymbol()=="S"][0]
ch2 = [n for n in s.GetNeighbors() if n.GetSymbol()=="C" and not n.GetIsAromatic()][0]
frag_mol = Chem.FragmentOnBonds(m, [m.GetBondBetweenAtoms(s.GetIdx(), ch2.GetIdx()).GetIdx()], addDummies=True)
frags = Chem.GetMolFrags(frag_mol, asMols=True, sanitizeFrags=True)
keep = [f for f in frags if any(a.GetSymbol()=="S" for a in f.GetAtoms())][0]
print("benzimidazole-sulfoxide fragment (dummy = pyridylmethyl):", Chem.MolToSmiles(keep))

def make_variant(keep, mode):
    rw = Chem.RWMol(keep)
    d = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum()==0][0]
    S = [a.GetIdx() for a in rw.GetAtoms() if a.GetSymbol()=="S"][0]
    O = [n.GetIdx() for n in rw.GetAtomWithIdx(S).GetNeighbors() if n.GetSymbol()=="O"][0]
    if mode == "thiol":
        rw.RemoveAtom(O)                    # drop the sulfinyl oxygen
    else:
        rw.GetBondBetweenAtoms(S,O).SetBondType(Chem.BondType.SINGLE)  # S=O -> S-OH
    for i in sorted([a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum()==0], reverse=True):
        rw.RemoveAtom(i)
    out = rw.GetMol(); Chem.SanitizeMol(out)
    return out

elec  = make_variant(keep, "sulfenic")
thiol = make_variant(keep, "thiol")
print("model electrophile (R-S-OH):", Chem.MolToSmiles(elec), rdMolDescriptors.CalcMolFormula(elec),
      "MW %.1f" % Descriptors.MolWt(elec))
print("retained moiety (R-SH):", Chem.MolToSmiles(thiol), rdMolDescriptors.CalcMolFormula(thiol),
      "MW %.1f" % Descriptors.MolWt(thiol))
assert elec.HasSubstructMatch(Chem.MolFromSmarts("[#6][#16X2][OX2H1]"))
assert thiol.HasSubstructMatch(Chem.MolFromSmarts("[#6][#16X2H1]"))

rxn = AllChem.ReactionFromSmarts("[c,C:1][S:2][O;H1].[S;H1:3]>>[c,C:1][S:2][S:3]")
cys  = Chem.AddHs(Chem.MolFromSmiles("N[C@@H](CS)C(=O)O"))
prods = rxn.RunReactants((Chem.AddHs(elec), cys))
prods = [Chem.RemoveHs(p[0]) for p in prods]
adduct = [p for p in prods if p.HasSubstructMatch(Chem.MolFromSmarts("[#16]-[#16]"))][0]
print("\nadduct (electrophile + Cys):", Chem.MolToSmiles(adduct), rdMolDescriptors.CalcMolFormula(adduct),
      "| S-S bond:", adduct.HasSubstructMatch(Chem.MolFromSmarts("[#16]-[#16]")))
Chem.MolToMolFile(adduct, "omeprazole_cys_adduct.mol")
Chem.MolToMolFile(elec, "omeprazole_electrophile.mol")

fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
print("Tanimoto(parent, electrophile) = %.3f ; electrophile heavy atoms %d of %d in parent"
      % (TanimotoSimilarity(fp.GetFingerprint(m), fp.GetFingerprint(elec)), elec.GetNumHeavyAtoms(), m.GetNumHeavyAtoms()))
json.dump(dict(parent=Chem.MolToSmiles(m), electrophile=Chem.MolToSmiles(elec),
               electrophile_formula=rdMolDescriptors.CalcMolFormula(elec),
               thiol=Chem.MolToSmiles(thiol),
               adduct=Chem.MolToSmiles(adduct), adduct_formula=rdMolDescriptors.CalcMolFormula(adduct)),
          open("omeprazole_chem.json","w"), indent=1)
