import re, gemmi
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors


def smiles_from_cif(path):
    lines = open(path).read().splitlines()
    # parse _pdbx_chem_comp_identifier loop
    rows=[]; hdr=[]; inloop=False
    for ln in lines:
        if ln.startswith('_pdbx_chem_comp_identifier.'):
            inloop=True; hdr.append(ln.split('.')[1].strip())
        elif inloop and ln.startswith('VGH') or (inloop and ln[:3] not in ('VGH',) and hdr and not ln.startswith('_') and ln.strip()):
            if hdr and (ln.startswith('"') or len(ln.split())>=4):
                rows.append(ln)
    # simpler: regex canonical SMILES lines
    for ln in lines:
        if 'SMILES_CANONICAL' in ln and 'OpenEye' in ln:
            return ln.split('"')[-2]
    for ln in lines:
        if 'SMILES_CANONICAL' in ln:
            return ln.split('"')[-2]
    raise ValueError('no smiles in '+path)

def build(smiles, name, seed=0xf00d):
    m = Chem.MolFromSmiles(smiles)
    m = Chem.AddHs(m)
    params = AllChem.ETKDGv3(); params.randomSeed = seed
    AllChem.EmbedMolecule(m, params)
    try:
        AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94s", maxIters=2000)
    except Exception as e:
        print(name, 'MMFF fail', e)
    mh = Chem.RemoveHs(m)
    AllChem.Compute2DCoords(mh)
    desc = dict(name=name, smiles=Chem.MolToSmiles(mh),
                mw=Descriptors.MolWt(mh), logP=Crippen.MolLogP(mh),
                tpsa=rdMolDescriptors.CalcTPSA(mh),
                hbd=rdMolDescriptors.CalcNumHBD(mh), hba=rdMolDescriptors.CalcNumHBA(mh),
                rotb=rdMolDescriptors.CalcNumRotatableBonds(mh),
                rings=rdMolDescriptors.CalcNumRings(mh),
                heavy=mh.GetNumHeavyAtoms(),
                formula=rdMolDescriptors.CalcMolFormula(mh))
    return m, desc

ligs = {
 'crizotinib': '/app/data/raw/pdb/VGH.cif',
 'BPTES': '/app/data/raw/pdb/04A.cif',
 'DON': '/app/data/raw/pdb/ONL.cif',
 'CB839': '/app/data/raw/pdb/63J.cif'}
import json, pandas as pd
rows=[]
mols={}
for name, path in ligs.items():
    smi = smiles_from_cif(path)
    m, desc = build(smi, name)
    mols[name]=m
    rows.append(desc)
    w=Chem.SDWriter(f'/app/analysis/link2/ligands/{name}.sdf'); w.write(m); w.close()
pd.DataFrame(rows).to_csv('/app/analysis/link2/results_ligand_descriptors.csv', index=False)
print(pd.DataFrame(rows).to_string(index=False))
