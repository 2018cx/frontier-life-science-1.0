from pathlib import Path
import re,json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetDihedralRad
D=Path('/app/analysis/docking'); RAW=Path('/app/data/raw')
template=Chem.MolFromMolFile(str(RAW/'3JD_ideal.sdf'),removeHs=True)
smiles='NC(=O)c1cccc2cn(-c3ccc([C@@H]4CCCNC4)cc3)nc12'
sdf=Chem.MolFromSmiles(smiles)
print('TOPOLOGY_CHECK',template.HasSubstructMatch(sdf),sdf.HasSubstructMatch(template))
# A new conformer whose coordinates are exactly purchased ordering from vdocking.
matches=template.GetSubstructMatches(sdf,match_mode='all')
print('MATCHES possible',len(matches),matches[:5])
if not matches:
 print('No symmetry-mode-independent template mapping.CALIBRATION_NOT_PASSED');raise SystemExit(1)
# Iterate all chemically equivalent assignments; maximum standard reported RMSD cannot hide automorphism.
# Original sdf ideal coordinates ordered exactly same as template; parse any poses selecting every heavy atom before hydrogen.
# Meeko branching changes input ordering but in poses only heavy atoms; all heavy-atom index candidates via
# variable input list order assigned by RDKit conversion from PDBQT with bond graph preserve.
from meeko import PDBQTMolecule,RDKitMolCreate
for name in ['reference_3JD','CVL218']:
 qmol=PDBQTMolecule.from_file(str(D/f'{name}_poses.pdbqt'),skip_typing=True)
 pose=list(qmol)[0]
 m=RDKitMolCreate.from_pdbqt_qmol if False else None
 # add pose to template gives reordered atoms by template bond assignment; get RP smiles ordered matches from original meeko writer.
 mol=RDKitMolCreate.combine_rdkit_mols(template,template)
 # Direct reconstruct via conserved meeko order mapping read through PDBQTMolecule _atoms; map input PDBQT using one-to-one canonical SMILES mapping.
 expected=Chem.MolFromMolFile(str(RAW/'3JD_ideal.sdf') if name=='reference_3JD' else str(RAW/'pubchem_71488522.sdf'),removeHs=True)
 # use template as query: match_mode all; expected atom-internally order maps smiles atom order -> exact expected canonical order, obtains correspondence of input expected template_graph.
 # Branched input is explicit connection topology get map from MolFromPDBXqt parse.
 heavy=np.asarray(pose._positions)[~np.isin(pose._atoms['atom_type'],['HD'])]
 print('heavy from pose',name,heavy.shape,'template',template.GetNumAtoms(),'match template_smiles',template.GetSubstructMatch(sdf,match_mode='all'))
# Reference original component atom and order provided by CIF: use RDKit identities array from raw PDB builder with proximity graph; obtain input mapping by Dihedral preservation.
def coordinates(pdbqt):
 lines=[]
 for l in Path.read_text(D/pdbqt).splitlines():
  if l.startswith(('ATOM','HETATM')):
   lines.append({'name':l[12:16].strip(),'coord':np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])],dtype=float),'element':l[76:78].strip()})
 return lines
# Chemistry graph determines conversion between input and canonical SMILES using input SDF conformer maximum common substructure.
expected=Chem.MolFromSmiles(smiles)
expected=Chem.AddHs(expected)
AllChem.MMFFOptimizeMolecule(expected,maxIters=500)
from rdkit.Chem.rdMolDescriptors import CalcNumRings
# Redetermine original SDF atom order -> original input PDBQT through internal SMILES order map.
# SMILES remarks: one-based idx in canonical SMILES atom world -> input atom number.
rem=(D/'reference_3JD.pdbqt').read_text()
pairs=[]
for l in rem.splitlines():
 if l.startswith('REMARK SMILES IDX'):
  v=l.split()[3:];pairs.extend([(int(v[i]),int(v[i+1])) for i in range(0,len(v),2)])
print('REMARK_ORDER_PAIRS',pairs)
canon_input_numbers={a:b for a,b in pairs}
input_idx_to_spiral={b-1:a for a,b in pairs}
coarse_temp=Chem.MolFromSmarts(smiles) if False else Chem.MolFromSmiles(smiles)
match_tm=template.GetSubstructMatch(coarse_temp,match_mode='all')
print('DIRECT_TEMPLATE_MATCH_SMILES',match_tm)
template_crystal=Chem.MolFromMolFile(str(RAW/'3JD_ideal.sdf'),removeHs=True)
for match in template.GetSubstructMatches(coarse_temp,match_mode='all'):
 # Positions reference ordered raw effective row from redocked list derive output candidate canonical atom index mapped by input structure's smiles order dictionary.
 # observed output canonical order read from byte lines retains original input order, build input index list from remark.
 # any pair says input atom number first, canonical smile index second (post PDBQT output example has 16 in input 17, smile first N/compound wise).
 input_order=[None]*(expected.GetNumAtoms() if False else 24)
 # original PDBKT atom input heavy atoms = remark order matches? sort mapping canonical index from first item
 for first,second in pairs:
  if second<=24:
   input_order[second-1]=first-1
 print('candidate',match,'inputorder',input_order)
# use atoms such as amide N O anchors names based graph canonical order allows transfer original known coordinates under matching
# canonical atom order in created SMILES matches original chemical template the above match.
received=[]
for l in Path.read_text(D/'reference_3JD_poses.pdbqt').splitlines():
 if l.startswith(('ATOM','HETATM')):
  received.append(l[12:16].strip())
print('RECEIVED_POSE_NAME_ORDER',received)
# final parse PDBQT with Meeko reverse rdkit converter gives proper canonical atom ordering automatically.
for name,template_name in [('reference_3JD','3JD_ideal.sdf'),('CVL218','pubchem_71488522.sdf')]:
 q=PDBQTMolecule.from_file(str(D/f'{name}_poses.pdbqt'),skip_typing=True)
 poses=list(q)
 mol=template=Chem.MolFromMolFile(str(RAW/template_name),removeHs=False)
 try:
  reverse=RDKitMolCreate.add_pose_to_mol(mol,qmol=q,pose_id=0)
  print('reverse mol',reverse, reverse.GetNumAtoms() if reverse else '')
  if reverse:
   Chem.MolToMolFile(reverse,str(D/f'{name}_top.sdf'),kekulize=False)
 except Exception as exc:print('reverse exception',type(exc),exc)
