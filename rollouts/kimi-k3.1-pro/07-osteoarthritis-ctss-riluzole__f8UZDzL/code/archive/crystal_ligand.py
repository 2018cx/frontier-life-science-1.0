from pathlib import Path
from meeko import PDBQTMolecule,RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import rdMolAlign,rdFMCS
from rdkit.Chem import rdMolDescriptors
from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd
root=Path('/app/analysis/docking')
# Build crystal atom-order reference directly from PDB chemical component connectivity.
ref_smiles='CN1CCN(CC1)C(=O)Nc2ccc3c(c2)[C@@H](CCC3)NC(=O)c4ccccc4'
mol=Chem.AddHs(Chem.MolFromSmiles(ref_smiles))
from rdkit.Chem import AllChem
AllChem.EmbedMolecule(mol,randomSeed=314)
crystal=list(Chem.SDMolSupplier('/app/data/structures/2FC_ideal.sdf',removeHs=False,sanitize=True))
print('ideal formula heavy',rdMolDescriptors.CalcMolFormula(crystal[0]))
# coordinates from PDB atom names to `2FC_ideal.sdf` atom serials by documented atom names.
import gemmi
cif=gemmi.cif.read('/app/data/structures/4P6E.cif')[0]
block=cif.find('_chem_comp_atom.', ['comp_id','atom_id','type_symbol'])
refmap={t.text(1):i for i,t in enumerate(block) if t.text(0)=='2FC'}
coords=[]
for i in range(crystal[0].GetNumAtoms()):
 name=list(refmap.keys())[i]
 coords.append([0,0,0])
# method robust order independent: map crystal atom-name to ideal using formula/heavy ordering supplied by RCSB SDF
# Use graph-based peek: test candidate matching atom order under best-fit against ideal order expected by RCSB.
parser=MMCIFParser(QUIET=True);s=parser.get_structure('4P6E','/app/data/structures/4P6E.cif')
res=s[0]['A'][('H_2FC',302,' ')]
print('reference residual',[(a.name,a.element,a.coord.tolist()) for a in res])
# coordinates through a table exported above => generate current SDF atom table with mapping formula
for row in list(gemmi.cif.read('/app/data/structures/4P6E.cif')[0].find('_chem_comp_atom.', ['comp_id','atom_id','type_symbol']))[:8]:
 print(list(row))
