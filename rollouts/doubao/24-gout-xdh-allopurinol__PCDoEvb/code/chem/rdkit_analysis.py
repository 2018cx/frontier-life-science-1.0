from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs, Descriptors, rdMolDescriptors
import glob, json, os
name_map={'allopurinol':'allopurinol','oxypurinol':'oxypurinol','xanthine':'xanthine',
          'hypoxanthine':'hypoxanthine','uric':'uric_acid'}
mols={}
for f in sorted(glob.glob('/app/analysis/chem/*.sdf')):
    base=os.path.basename(f).split('_')[0]
    name=name_map[base]
    m=next(iter(Chem.SDMolSupplier(f)))
    m=Chem.AddHs(m)
    if m.GetNumConformers()==0:
        AllChem.EmbedMolecule(m, randomSeed=42)
    mols[name]=Chem.RemoveHs(m)
fps={k:AllChem.GetMorganFingerprintAsBitVect(m,2,2048) for k,m in mols.items()}
print(f"{'pair':36s} {'Tanimoto':>8s}  formulas (MW)")
for drug in ['allopurinol','oxypurinol']:
    for b in ['hypoxanthine','xanthine','uric_acid']:
        t=DataStructs.TanimotoSimilarity(fps[drug],fps[b])
        print(f"{drug+' vs '+b:36s} {t:8.3f}  {rdMolDescriptors.CalcMolFormula(mols[drug])} ({Descriptors.MolWt(mols[drug]):.2f}) vs {rdMolDescriptors.CalcMolFormula(mols[b])} ({Descriptors.MolWt(mols[b]):.2f})")
print()
for k in ['allopurinol','oxypurinol','hypoxanthine','xanthine','uric_acid']:
    m=mols[k]
    print(f"{k:13s} {Chem.MolToSmiles(m):42s} {rdMolDescriptors.CalcMolFormula(m):9s} MW={Descriptors.MolWt(m):7.2f} heavy={m.GetNumHeavyAtoms()} ringN={sum(1 for a in m.GetAtoms() if a.GetSymbol()=='N')}")
print()
for d,b in [('allopurinol','hypoxanthine'),('oxypurinol','xanthine')]:
    fd,fb=rdMolDescriptors.CalcMolFormula(mols[d]),rdMolDescriptors.CalcMolFormula(mols[b])
    print(f"{d} vs {b}: identical molecular formula {fd}: {fd==fb}")
json.dump({k:Chem.MolToSmiles(m) for k,m in mols.items()}, open('/app/analysis/chem/rdkit_smiles.json','w'), indent=1)
