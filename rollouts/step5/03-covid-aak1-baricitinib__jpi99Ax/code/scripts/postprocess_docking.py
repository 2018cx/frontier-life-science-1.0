import json,pathlib
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, Descriptors
from scipy.optimize import linear_sum_assignment

ROOT=pathlib.Path('/app/analysis');RAW=ROOT/'raw/structures';DOCK=ROOT/'docking';OUT=ROOT/'results'
STRUCTURES={'9QB5':'F7I','5TE0':'XIN','5L4Q':'LKB','4WSQ':'KSA','8GMC':'YFV','8GMD':'ZRR','6VN8':'3JW','4W9X':'3JW'}
FILES={
 ('9QB5','3JW'):'3JW_baricitinib.sdf',('5TE0','3JW'):'3JW_baricitinib.sdf',('5L4Q','3JW'):'3JW_baricitinib.sdf',
 ('4WSQ','3JW'):'3JW_baricitinib.sdf',('8GMC','3JW'):'3JW_baricitinib.sdf',('8GMD','3JW'):'3JW_baricitinib.sdf',
 ('6VN8','3JW'):'3JW_redock.sdf',('4W9X','3JW'):'3JW_redock.sdf',
 ('5TE0','XIN'):'XIN_redock.sdf',('4WSQ','KSA'):'KSA_redock.sdf',('8GMC','YFV'):'YFV_redock.sdf',('8GMD','ZRR'):'ZRR_redock.sdf',
}

def element_of(line):
    element=line[76:78].strip()
    if element:return element.upper()
    atom=line[12:16].strip().lstrip('0123456789')
    return atom[:1].upper() if atom else ''

def heavy_coords(path,comp):
    chosen={}
    for line in path.read_text().splitlines():
        if not line.startswith('HETATM') or line[17:20].strip()!=comp or element_of(line)=='H':continue
        key=line[12:16].strip();alt=line[16]
        if key not in chosen or (alt in [' ','A'] and chosen[key][0] not in [' ','A']):chosen[key]=(alt,line)
    coords=np.array([[float(line[30:38]),float(line[38:46]),float(line[46:54])] for _,line in chosen.values()])
    if not len(coords):raise ValueError(f'no heavy atoms {path} {comp}')
    return coords

def read_poses(path):
    supplier=Chem.SDMolSupplier(str(path),sanitize=False,removeHs=False)
    poses=[]
    for mol in supplier:
        if mol is None:continue
        try:mol=Chem.RemoveHs(mol,sanitize=False)
        except Exception:pass
        poses.append(mol)
    return poses

results=[];errors=[]
for (entry,ligand),filename in FILES.items():
    path=DOCK/entry/filename
    if not path.exists() or path.stat().st_size==0:
        errors.append({'entry_id':entry,'ligand_id':ligand,'error':'missing/empty pose file'});continue
    poses=read_poses(path)
    if not poses:
        errors.append({'entry_id':entry,'ligand_id':ligand,'error':'no readable poses'});continue
    native=STRUCTURES[entry];top=poses[0];probe=top.GetConformer().GetPositions();ref=heavy_coords(RAW/f'{entry}.pdb',native)
    distances=np.linalg.norm(probe[:,None,:]-ref[None,:,:],axis=2)
    result={'entry_id':entry,'ligand_id':ligand,'role':'redock_control' if ligand==native else 'baricitinib',
            'n_poses':len(poses),'best_affinity_kcal_mol':float(min(float(m.GetProp('minimizedAffinity')) for m in poses if m.HasProp('minimizedAffinity'))),
            'top_pose_centroid_distance_to_native_A':float(np.linalg.norm(probe.mean(axis=0)-ref.mean(axis=0))),
            'native_heavy_atoms_within_2A_of_top_pose_fraction':float(np.mean(distances.min(axis=0)<2.0)),
            'probe_heavy_atom_count':int(len(probe)),'native_heavy_atom_count':int(len(ref))}
    if ligand==native:
        rows,cols=linear_sum_assignment(distances)
        result['assigned_heavy_atom_RMSD_to_crystal_A']=float(np.sqrt(np.mean(distances[rows,cols]**2)))
        result['median_nearest_native_atom_distance_A']=float(np.median(distances.min(axis=1)))
    protein_lines=[line for line in (RAW/f'{entry}.pdb').read_text().splitlines() if line.startswith('ATOM  ') and element_of(line)!='H']
    protein_coords=np.array([[float(line[30:38]),float(line[38:46]),float(line[46:54])] for line in protein_lines])
    contact_distances=np.linalg.norm(probe[:,None,:]-protein_coords[None,:,:],axis=2)
    contacts=set()
    for _,protein_index in zip(*np.where(contact_distances<3.5)):
        line=protein_lines[protein_index];contacts.add(f'{line[17:20].strip()}{line[22:26].strip()}')
    result['protein_heavy_atom_contacts_under_3_5A']=sorted(contacts)
    results.append(result)

bar=Chem.SDMolSupplier(str(RAW/'3JW_ideal.sdf'),removeHs=True)[0]
identity={'source':'https://files.rcsb.org/ligands/download/3JW_ideal.sdf','name':bar.GetProp('_Name') if bar.HasProp('_Name') else None,
          'smiles':Chem.MolToSmiles(bar),'formula':rdMolDescriptors.CalcMolFormula(bar),
          'exact_mass':rdMolDescriptors.CalcExactMolWt(bar),'average_mass':Descriptors.MolWt(bar),'heavy_atom_count':bar.GetNumHeavyAtoms()}
(OUT/'docking_results.json').write_text(json.dumps({'results':results,'errors':errors,'baricitinib_identity':identity},indent=2)+'\n')
(OUT/'baricitinib_identity.json').write_text(json.dumps(identity,indent=2)+'\n')
for result in results:print(json.dumps(result))
print('ERRORS',json.dumps(errors))
print('BARICITINIB IDENTITY',json.dumps(identity))
