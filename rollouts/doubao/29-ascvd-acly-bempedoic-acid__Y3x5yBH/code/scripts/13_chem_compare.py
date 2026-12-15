import sys, json; sys.path.insert(0,"scripts")
from httphelp import Robust
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs, Descriptors, rdMolDescriptors
H=Robust()
def rcsb_smiles(comp):
    d=H.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp}",tries=12).json()
    return d["rcsb_chem_comp_descriptor"]["SMILES"], d["chem_comp"]["name"], d["chem_comp"]["formula"]
mols={}
# PubChem-derived
mols["bempedoic_acid"]=Chem.MolFromSmiles(json.load(open("data/pubchem_bempedoic_props.json"))["SMILES"])
mols["bempedoyl_CoA"]=Chem.MolFromSmiles(next(Chem.SDMolSupplier("data/bempedoyl_CoA_2d.sdf")).GetProp("SMILES") if False else json.load(open("data/pubchem_bempedoylCoA_props.json"))["SMILES"])
# RCSB components
for comp in ["W1K","ACO","Q5B","FLC","COA"]:
    sm,name,formula=rcsb_smiles(comp)
    m=Chem.MolFromSmiles(sm)
    mols[comp]=m
    print(comp,"=",name,"|",formula,"| heavy atoms:",m.GetNumHeavyAtoms())
names=list(mols)
fps={n:AllChem.GetMorganFingerprintAsBitVect(m,2,2048) for n,m in mols.items()}
print("\nTanimoto (Morgan r2):")
print("                   "+" ".join(f"{n[:12]:>12}" for n in names))
for a in names:
    print(f"{a[:18]:18s} "+" ".join(f"{DataStructs.TanimotoSimilarity(fps[a],fps[b]):12.3f}" for b in names))
# substructure checks
ba=mols["bempedoic_acid"]; bc=mols["bempedoyl_CoA"]; w1k=mols["W1K"]
print("\nbempedoic acid as substructure of bempedoyl-CoA:", bc.HasSubstructMatch(ba))
# acid vs thioester: replace terminal C(=O)O of bempedoic with C(=O)S -> custom fragment
frag=Chem.MolFromSmiles("CC(C)(CCCCCC(CCCCCC(C)(C)C(=O)S)O)C(=O)O")
print("bempedoic acyl-thioester fragment in bempedoyl_CoA:", bc.HasSubstructMatch(frag))
print("same fragment in W1K:", w1k.HasSubstructMatch(frag))
coa_thio=Chem.MolFromSmiles("C(=O)SCCNC(=O)CCNC(=O)")
print("CoA thioester linker in bempedoyl_CoA:", bc.HasSubstructMatch(coa_thio), "| in W1K:", w1k.HasSubstructMatch(coa_thio))
print("W1K formula:", rdMolDescriptors.CalcMolFormula(w1k), "| bempedoyl_CoA formula:", rdMolDescriptors.CalcMolFormula(bc))
print("MW W1K %.1f | bempedoyl_CoA %.1f | bempedoic acid %.1f"%(Descriptors.MolWt(w1k),Descriptors.MolWt(bc),Descriptors.MolWt(ba)))
res={"tanimoto":{a:{b:DataStructs.TanimotoSimilarity(fps[a],fps[b]) for b in names} for a in names},
     "substr":{"acid_in_bempedoylCoA":bc.HasSubstructMatch(ba),"acylthio_in_bempedoylCoA":bc.HasSubstructMatch(frag),
               "acylthio_in_W1K":w1k.HasSubstructMatch(frag),"coa_linker_in_W1K":w1k.HasSubstructMatch(coa_thio)}}
json.dump(res, open("outputs/chem_comparison.json","w"), indent=1)
