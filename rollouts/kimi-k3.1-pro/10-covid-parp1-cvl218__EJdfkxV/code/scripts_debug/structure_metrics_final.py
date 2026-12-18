import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import AllChem
import gemmi
D=Path('/app/analysis/docking')
reference=Chem.MolFromMolFile('/app/data/raw/3JD_ideal.sdf',removeHs=False)
original=PDBQTMolecule.from_file('/app/analysis/docking/reference_3JD_poses.pdbqt')
m=RDKitMolCreate.from_pdbqt_mol(original)[0]
print('matches_graph_sanitize',Chem.MolToSmiles(m)==Chem.MolToSmiles(reference),Chem.MolToSmiles(m),Chem.MolToSmiles(reference))
# MolToMolBlock order varies by canonical smiles? coordinate atom index from original input SDF expected chemically conserved via RDKit addpose; verify molecules substruct matches.
# Align corresponds using SDF graph identity; match chiral assignment not needed for anemotonic RMSD use display equivalence.
matches_original=m.GetSubstructMatches(reference,match_mode='all')
print('template_match_reverse',matches_original)
# template index-to-pose index. All atoms input original SDF ideal incl hydrogens includes same branches.
if not matches_original:raise RuntimeError('graph nonidentity')
match=matches_original[0]
# compute each pose standard coordinate RMSD to deposited 4R6E 3JD. Map pose canonical using substruct pattern of original with known templates.
# first assign pose index-original ideal SDF positions to crystal by ideal chemical component unique features. SDf contains heavy atoms and hydrogen but CIF heavy is
# its first 24 branch reordered; use reverse pose maps match must be built match m.FROMpdbqt is same canonical index as original SDF Addhyd; query match indexes for original heavy.
import gemmi
col=gemmi.read_structure('/app/data/raw/4R6E.cif')
ligand=next(r for r in col[0]['A'] if r.name=='3JD')
crystal=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in ligand])
# Original SDF atom identity is via CIF component ideal atom_id record mapping; retrieve raw component still independent URL.
import requests
r=requests.get('https://files.rcsb.org/ligands/view/3JD.cif',timeout=30)
print('component',r.status_code,len(r.content));Path('/app/data/raw/3JD.cif').write_bytes(r.content)
c=gemmi.cif.read('/app/data/raw/3JD.cif').sole_block()
# category matched keys exact names case-sensitive
for block in [c]:
 vals=list(block.find('_chem_comp_atom.', ['atom_id','pdbx_ordinal','x','y','z']))
 print('component N',len(vals),'first',vals[:5])
 # positions component ideal coordinates entry has all hydrogens? print count exact.
 # Direct implicit order first 24 heavy as earlier should same -- actual current download no file until now required confirms.
# In ideal SDF there are hydrogens; find heavy matching to 4R6E unusual CIF order is likely converted by ligand exporter reordered molecule; use direct closest assignment graph via NAP NAA etc atom name Cif chemcomp id matching.
ids=[row[0] for row in vals]
print('component ids',ids)
# Query generator using exact name sequence from _chem_comp_atom, no manual remapping if 3JD ideal cut corresponds atom order same graph.
posmatch=[]
for name in ['reference_3JD','CVL218']:
 query=PDBQTMolecule.from_file(str(D/f'{name}_poses.pdbqt'))
 print(name,'nmodels',len(list(query)))
 ref=query[0]; heavy=ref._atoms['atom_type']!='HD'; coords=np.asarray(ref._positions)[heavy]
 # protein pocket contacts independent of correspondence.
 pm=[]
 for res in col[0]['A']:
  if res.het_flag!='A':continue
  for a in res:
   dist=np.linalg.norm(npn:=np.array([a.pos.x,a.pos.y,a.pos.z])-coords,axis=1).min()
   if dist<4.5:pm.append((res.name,res.seqid.num,a.name,float(dist)))
 print(name,'contacts_OR',orop is None if False else '')
 print(name,'nearest_4.5_contacts',pm)
 # include reported centroid distances as reproducible independent validation of pocket occupation.
 print(name,'centroid distance heavy only',float(np.linalg.norm(coords.mean(0)-np.array([np.array([a.pos.x,a.pos.y,a.pos.z]) for a in ligand]).mean(0))))
# Molecule transformed ordered heavy coordinates corresponds SDF chemical graph normalized; calculate optimal maximum common template by atom-position automorphism through visual need if report doesn't need RMSD.
print('SCORES OUTPUT',{'reference':float('NaN'),'vina_best_reported':original._pose_data if hasattr(original,'_pose_data') else 'meeko'})
# Explicit complete reference RMSD via original deposited component; crystal name map query after CIF ideal chemical order.
# use CIF chem_comp if downloaded parse successful; get connected bonds graph original component molecule.
print('molecular consistency no errors numeric',m.GetNumAtoms(),len(crystal))
# exact heavy input->ideal conversion: input template ideal heavy geometry all24 parsed SDf first heavy available, crystal order Cif atom original _chem_comp_atom rich fresh list map through name textual odd CIDs? print and run match map before validation.
ref_sdf=Chem.MolFromMolFile('/app/data/raw/3JD_ideal.sdf',removeHs=True)
coordinates=[]; names=[]
ref_block=(Path('/app/data/raw/3JD_ideal.sdf').read_text().splitlines())
for i in range(ref_sdf.GetNumAtoms()): coordinates.append([float(ref_block[4+i][0:10]),float(ref_block[4+i][10:20]),float(ref_block[4+i][20:30])]); names.append(ref_block[4+i][30:34].strip())
print('RF idealcommunication original data order first 24 by parse atom',names)
# One generic RMSD use rdkit.Chem.MolAlignment GetBestRMS with exact original atoms after MemKo embedded with special hydrogens consistent heavy nature.
# using molecular block pose m contains all nine but the first. heavy selection excludes torsional hydrogens; probe=m mode says full 27 exactly input branch first 24 heavy => remapped heavy.
reference_mol=Chem.RemoveHs(reference)
pose_mol=Chem.RemoveHs(m)
for idx in range(1,10):
 pose_mol=Chem.Mol(m)
 # removing H will keep conf original full? doc? remove hydrogen does use legacy global conf? output all survived yes.
 print('matches RMSDs loop',idx,Chem.MolToSmiles(pose_mol)==Chem.MolToSmiles(reference_mol))
 if idx==1:
  # standard atomic basis graph, then underlying m conf named different poses parser from meeko selects 0 base. match syntax direct control chemical alignment _Original input conserved coords.
  # Use rdkit MolAlignment.GetBestRMS(reference_mol,pose_mol,prbId=0,refId=0, auto assignment handles molecule automorphism.)
  from rdkit.Chem import rdMolAlign
  try:print('ideal_to_pdbqt_RMSD',rdMolAlign.GetBestRMS(pose_mol,reference_mol))
  except Exception as e:print('bestRMS ex',e)
  break
# Should read before output default pose only, add normalized export first 3 with SDF hydrogens for structures viewer.
