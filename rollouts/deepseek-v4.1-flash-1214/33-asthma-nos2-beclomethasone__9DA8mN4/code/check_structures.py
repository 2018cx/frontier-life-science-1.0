# Parse downloaded NOS2 structures and test geometric complementarity of beclomethasone to the heme pocket.
# We cannot pose accurately from rigid single conformation without docking; test all ligand C coordinates vs pocket volume and compute min distances.
import gzip,glob,math,json,numpy as np,io
# load beclomethasone SDF with RDKit -> conformer coords, MW, rotatable bonds
from rdkit import Chem
from rdkit.Chem import Descriptors,Lipinski,AllChem
m=Chem.MolFromSmiles('C[C@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)Cl)C')
print('beclomethasone atoms',m.GetNumAtoms(),'MW',Descriptors.MolWt(m),'rotbonds',Lipinski.NumRotatableBonds(m),'logP',Descriptors.MolLogP(m))
# Parsed PDB atoms within 6A of any NOS2 pocket HEM/ITU/AT2/S71 (protein coordinates aligned in same coords)
for fn in ['4NOS.pdb.gz','3E7G.pdb.gz','4CX7.pdb.gz']:
 with gzip.open('/app/analysis/data/'+fn,'rt',errors='ignore') as f: lines=f.readlines()
 pro=[l for l in lines if l.startswith('ATOM') and l[21]=='A'];het=[l for l in lines if l.startswith('HETATM') and l[21]=='A' and l[17:20].strip() in ['HEM','ITU','H4B','H2B','AT2','S71']]
 pc=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in pro]);hc=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in het])
 d=np.sqrt(((pc[:,None,:]-hc[None,:,:])**2).sum(2));near=pc[(d<7).any(1)]
 # approximate pocket bbox/spherical radius and proximity to catalytic heme
 heme=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in het if l[17:20].strip()=='HEM']);dhem=np.sqrt(((near[:,None,:]-heme[None,:,:])**2).sum(2)).min(1)
 print(fn,'protein atoms',len(pc),'pocket atoms<7A ligand',len(near),'bbox volume A3',np.prod(near.max(0)-near.min(0)),'pocket min-to-heme',dhem.min(),'n atoms within 5A heme',sum(dhem<5))
# PDB structure entries with steroid-like ligand check: list ligands
