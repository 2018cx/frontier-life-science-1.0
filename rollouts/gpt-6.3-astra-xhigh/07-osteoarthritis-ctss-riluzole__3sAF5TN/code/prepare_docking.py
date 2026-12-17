from pathlib import Path
import numpy as np, gemmi
from Bio.PDB import PDBParser, PDBIO, Select
from rdkit import Chem
from rdkit.Geometry import Point3D
ROOT=Path('/app/analysis/structures')
pdb=ROOT/'4P6G.pdb'
# Write chain A protein only, excluding solvent and crystallographic ligand.
structure=PDBParser(QUIET=True).get_structure('ctss',str(pdb))
class ProteinOnly(Select):
 def accept_chain(self, chain): return chain.id=='A'
 def accept_residue(self,residue): return residue.id[0]==' '
 def accept_atom(self,atom): return atom.element not in ('H','D')
io=PDBIO();io.set_structure(structure);io.save(str(ROOT/'4P6G_chainA_protein.pdb'),ProteinOnly())
# Reference inhibitor molecule: preserve crystallographic ligand coordinates
# from the component dictionary, with atom ordering matched to the deposited SDF.
block=gemmi.cif.read_file(str(ROOT/'2FZ.cif')).sole_block()
ids=list(block.find_values('_chem_comp_atom.atom_id'))
elements=list(block.find_values('_chem_comp_atom.type_symbol'))
coords=np.array([[float(block.find_values(f'_chem_comp_atom.model_Cartn_{axis}')[i]) for axis in ('x','y','z')] for i in range(len(ids))])
m=Chem.SDMolSupplier(str(ROOT/'2FZ_ideal.sdf'),removeHs=False)[0]
assert m is not None and m.GetNumAtoms()==len(ids)==len(elements)
assert [a.GetSymbol() for a in m.GetAtoms()]==elements
conf=Chem.Conformer(m.GetNumAtoms())
for i,xyz in enumerate(coords): conf.SetAtomPosition(i,Point3D(*map(float,xyz)))
m.RemoveAllConformers();m.AddConformer(conf)
writer=Chem.SDWriter(str(ROOT/'2FZ_native_pose.sdf'));writer.write(m);writer.close()
# Riluzole: use PubChem deposited 3D structure, add hydrogens if needed.
r=Chem.SDMolSupplier(str(ROOT/'riluzole_3d.sdf'),removeHs=False)[0]
assert r is not None
if not any(a.GetSymbol()=='H' for a in r.GetAtoms()): r=Chem.AddHs(r,addCoords=True)
writer=Chem.SDWriter(str(ROOT/'riluzole_dock.sdf'));writer.write(r);writer.close()
print('protein atoms',sum(1 for l in open(ROOT/'4P6G_chainA_protein.pdb') if l.startswith('ATOM')))
print('2FZ atoms',m.GetNumAtoms(),'riluzole atoms',r.GetNumAtoms())
print('pocket center',np.mean([a.coord for a in structure[0]['A'][('H_2FZ',301,' ')] if a.element not in ('H','D')],axis=0).tolist())
