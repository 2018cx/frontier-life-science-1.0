from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, DataStructs
import requests, subprocess, os, math, json
import numpy as np
from Bio.PDB import PDBParser, Select, PDBIO
from pathlib import Path
S=Path('/app/data/structures'); L=Path('/app/data/drug'); O=Path('/app/analysis/docking'); O.mkdir(parents=True,exist_ok=True)
# Get reference ligand C4P from 1NQC by extracting residue HETATM and reconstructing from RCSB Chemical Component dictionary
# RCSB ligand component API has descriptors but not bonds? Use PDB ligand ideal SDF
r=requests.get('https://files.rcsb.org/ligands/view/C4P_ideal.sdf',timeout=30);print('C4P ideal',r.status_code,len(r.content));open(L/'C4P.sdf','wb').write(r.content)
r=requests.get('https://files.rcsb.org/ligands/view/C4P.cif',timeout=30);print('C4P cif',r.status_code,len(r.content))
# receptor from 1NQC chain A protein only (co-crystal center)
parser=PDBParser(QUIET=True); st=parser.get_structure('1nqc',S/'1NQC.pdb')
# identify ligand atom center
pts=[]
for atom in st.get_atoms():
 res=atom.get_parent(); name=res.get_resname()
 if name=='C4P': pts.append(atom.coord)
pts=np.array(pts); center=pts.mean(0)
print('lig center',center,'n atoms',len(pts))
# Use 1NQC chain A complete protein (remove HETATM except altloc A)
class ProteinOnly(Select):
 def accept_residue(self,res): return res.id[0]==' ' and res.get_parent().id=='A'
 def accept_atom(self,a): return a.get_parent().get_parent().id=='A' and a.get_parent().id[0]==' ' and a.get_altloc() in [' ','A'] and a.element!='H'
io=PDBIO();io.set_structure(st);io.save(str(O/'receptor_raw.pdb'),select=ProteinOnly())
print('saved receptor')
# Meeko receptor prep
def run(cmd):
 print('RUN',' '.join(map(str,cmd))); subprocess.run(cmd,check=True)
run(['/home/agent/.local/bin/mk_prepare_receptor.py','--read_pdb',str(O/'receptor_raw.pdb'),'-o',str(O/'receptor'),'-p'])
# Prepare riluzole (neutral deprotonated/protonated variants)
mol=Chem.SDMolSupplier(str(L/'riluzole.sdf'),removeHs=False)[0]
# use protomer neutral and protonated N-amino? riluzole pKa ~3 (benzothiazole amine protonated at physiological pH)
for name,smi in [('riluzole_neutral','C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N'),('riluzole_plus','C1=CC2=C(C=C1OC(F)(F)F)SC(=[NH2+])N2')]:
 m=Chem.AddHs(Chem.MolFromSmiles(smi));AllChem.EmbedMolecule(m,randomSeed=42);AllChem.MMFFOptimizeMolecule(m)
 Chem.MolToMolFile(m,str(L/(name+'.mol')))
 run(['/home/agent/.local/bin/mk_prepare_ligand.py','-i',str(L/(name+'.mol')),'-o',str(O/(name+'.pdbqt'))])
# C4P active ligand sdf prep
m=Chem.SDMolSupplier(str(L/'C4P.sdf'),removeHs=False)[0]
print('C4P mol',m is not None, Chem.MolToSmiles(Chem.RemoveHs(m)) if m else None)
# save roc and render controls
if m:
 AllChem.AssignBondOrdersFromTemplate(m,m)
 mh=Chem.AddHs(Chem.RemoveHs(m));AllChem.EmbedMolecule(mh,randomSeed=42);AllChem.MMFFOptimizeMolecule(mh)
 Chem.MolToMolFile(mh,str(L/'C4P_mol.mol'))
 run(['/home/agent/.local/bin/mk_prepare_ligand.py','-i',str(L/'C4P_mol.mol'),'-o',str(O/'C4P.pdbqt')])
# write config box
box=10.0
for lig in ['riluzole_neutral','riluzole_plus','C4P']:
 cfg=f'''receptor = {O/'receptor.pdbqt'}\nligand = {O/(lig+'.pdbqt')}\ncenter_x = {center[0]:.3f}\ncenter_y = {center[1]:.3f}\ncenter_z = {center[2]:.3f}\nsize_x = {box}\nsize_y = {box}\nsize_z = {box}\nexhaustiveness = 32\nnum_modes = 9\nseed = 42\ncpu = 4\nout = {O/(lig+'_out.pdbqt')}\n'''
 open(O/(lig+'.conf'),'w').write(cfg)
print('done')
