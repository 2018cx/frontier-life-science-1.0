from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
import json
chebi={
 'beclomethasone':'[H][C@@]12C[C@H](C)[C@](O)(C(=O)CO)[C@@]1(C)C[C@H](O)[C@@]1(Cl)[C@@]2([H])CCC2=CC(=O)C=C[C@@]21C',
 'beclomethasone_dipropionate':'[H][C@@]12C[C@H](C)[C@](OC(=O)CC)(C(=O)COC(=O)CC)[C@@]1(C)C[C@H](O)[C@@]1(Cl)[C@@]2([H])CCC2=CC(=O)C=C[C@@]21C',
 '1400W':'CC(=N)NCc1cccc(CN)c1',
 'dexamethasone':'[H][C@@]12C[C@@H](C)[C@](O)(C(=O)CO)[C@@]1(C)C[C@H](O)[C@@]1(F)[C@@]2([H])CCC2=CC(=O)C=C[C@@]21C',
 'L-NAME':'COC(=O)[C@@H](N)CCCNC(=N)N[N+](=O)[O-]',
}
props={}
for name,smi in chebi.items():
    m=Chem.MolFromSmiles(smi)
    m=Chem.AddHs(m)
    ps=AllChem.ETKDGv3(); ps.randomSeed=42; ps.enforceChirality=True
    ok=AllChem.EmbedMolecule(m,ps)
    assert ok==0, name
    try: AllChem.MMFFOptimizeMolecule(m, mmffVariant='MMFF94s', maxIters=2000)
    except Exception as e: print('mmff fail', name, e)
    Chem.MolToMolFile(m, f'raw/ligands/{name}.sdf')
    props[name]={'formula':rdMolDescriptors.CalcMolFormula(m), 'MW':round(Descriptors.MolWt(m),2),
                 'logP':round(Descriptors.MolLogP(m),2),'TPSA':round(rdMolDescriptors.CalcTPSA(m),2),
                 'n_heavy':m.GetNumHeavyAtoms(), 'inchi':Chem.MolToInchi(Chem.RemoveHs(m))[:60]}
print(json.dumps(props, indent=1))
json.dump(props, open('results/ligand_props.json','w'), indent=1)
