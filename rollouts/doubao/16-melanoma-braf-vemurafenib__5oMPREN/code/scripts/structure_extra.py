import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser

pub=Chem.MolFromMolBlock(open('vemurafenib_pubchem.sdf').read().split('$$$$')[0])
pdb=open('3OG7.pdb').read().splitlines()
ligA=[l for l in pdb if l.startswith('HETATM') and l[17:20].strip()=='032' and l[21]=='A']
frag=Chem.MolFromPDBBlock('\n'.join(ligA)+'\n', sanitize=False, removeHs=True)
mapped=AllChem.AssignBondOrdersFromTemplate(pub, frag)
match=mapped.GetSubstructMatch(pub)  # mapped atom idx -> pub idx
atom_map=[(i,match[i]) for i in range(mapped.GetNumAtoms())]
rmsd=AllChem.AlignMol(pub, mapped, atomMap=[(b,a) for a,b in atom_map])
print('best-fit heavy-atom RMSD PubChem3D vs co-crystal pose: %.2f A'%rmsd)

# polar contacts (N/O/S within 3.5 A), donor/acceptor inventory
parser=PDBParser(QUIET=True); prot=parser.get_structure('b','3OG7.pdb')[0]['A']
ligres=[r for r in prot.get_residues() if r.get_resname()=='032'][0]
pol={'N','O','S'}
lig_atoms=[a for a in ligres.get_atoms() if a.element in pol]
print('\npolar contacts <=3.5 A:')
for res in prot:
    if res.get_id()[0]!=' ': continue
    for pa in res.get_atoms():
        if pa.element not in pol: continue
        for la in lig_atoms:
            d=float(np.linalg.norm(pa.coord-la.coord))
            if d<=3.5:
                print('protein %s%d:%s  --  ligand :%s  %.2f A'%(res.get_resname(),res.get_id()[1],pa.get_name(),la.get_name(),d))
# ligand exposure / occupancy
occ=set(round(a.get_occupancy(),2) for a in ligres.get_atoms())
print('\nligand occupancy:', occ, '| chain B ligand present:', any(r.get_resname()=='032' for r in parser.get_structure('b2','3OG7.pdb')[0]['B'].get_residues()))
