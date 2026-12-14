import os
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
OUT='/app/analysis/link2_struct/ligands_3d'
os.makedirs(OUT, exist_ok=True)

def cif_smiles(path):
    cact=None; first=None
    for line in open(path):
        if 'SMILES' not in line: continue
        import re
        m=re.search(r'"([^"]+)"', line)
        if not m: continue
        if first is None: first=m.group(1)
        if 'CACTVS' in line: cact=m.group(1)
    return cact or first

for cid in ['657','GNF','O64','Q1H','AIN','IBP','CFF','NPX']:
    smi=cif_smiles(f'/app/analysis/link2_struct/ligands/{cid}.cif')
    mol=Chem.MolFromSmiles(smi)
    assert mol is not None, cid
    mh=Chem.AddHs(mol)
    p=AllChem.ETKDGv3(); p.randomSeed=42; p.numThreads=8
    rc=AllChem.EmbedMolecule(mh,p)
    assert rc==0, (cid,rc)
    try: AllChem.MMFFOptimizeMolecule(mh, mmffVariant='MMFF94s', maxIters=2000)
    except Exception as e: print('MMFF fail',cid,e)
    fw=Chem.SDWriter(f'{OUT}/{cid}.sdf'); fw.write(mh); fw.close()
    plain=Chem.RemoveHs(mh)
    print(cid, rdMolDescriptors.CalcMolFormula(plain), 'MW', round(rdMolDescriptors.CalcExactMolWt(plain),2), 'heavy', plain.GetNumHeavyAtoms())
