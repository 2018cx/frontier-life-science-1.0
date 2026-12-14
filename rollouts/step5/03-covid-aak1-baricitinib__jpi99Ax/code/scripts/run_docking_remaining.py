import concurrent.futures, json, pathlib, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

ROOT=pathlib.Path('/app/analysis');RAW=ROOT/'raw/structures';DOCK=ROOT/'docking';SMINA=ROOT/'bin/smina'
STRUCTURES={'9QB5':'F7I','5TE0':'XIN','5L4Q':'LKB','4WSQ':'KSA','8GMC':'YFV','8GMD':'ZRR','6VN8':'3JW','4W9X':'3JW'}

def heavy_coords(path,comp):
    coords=[];seen=set()
    for line in path.read_text().splitlines():
        if not line.startswith('HETATM') or line[17:20].strip()!=comp or line[76:78].strip()=='H':continue
        key=(line[12:16].strip(),line[26],line[16])
        if key in seen:continue
        seen.add(key);coords.append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
    if not coords:raise ValueError(f'no atoms {path} {comp}')
    return np.array(coords)

def crystal_mol(path,comp):
    lines=[line for line in path.read_text().splitlines() if line.startswith('HETATM') and line[17:20].strip()==comp]
    mol=Chem.MolFromPDBBlock('\n'.join(lines)+'\nEND\n',sanitize=True,removeHs=True)
    if mol is None:mol=Chem.MolFromPDBBlock('\n'.join(lines)+'\nEND\n',sanitize=False,removeHs=True)
    if mol is None:raise ValueError(f'cannot parse {comp}')
    return mol

def run_job(entry,native,ligand):
    out=DOCK/entry;box=json.loads((out/'box.json').read_text());center=box['center']
    stem=f'{ligand}_'+('redock' if ligand==native else 'baricitinib');output=out/f'{stem}.sdf'
    if output.exists() and output.stat().st_size>0:return entry,ligand,output,None
    cmd=[str(SMINA),'-r',str(out/'receptor.pdbqt'),'-l',str(out/f'{ligand}.pdbqt'),
         '--center_x',str(center[0]),'--center_y',str(center[1]),'--center_z',str(center[2]),
         '--size_x','24','--size_y','24','--size_z','24','--num_modes','10','--exhaustiveness','16',
         '--energy_range','5','--seed','20261210','--cpu','1','-o',str(output),'--log',str(out/f'{stem}.log')]
    try:
        with (out/f'{stem}.command.log').open('w') as log:subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        return entry,ligand,output,None
    except Exception as exc:return entry,ligand,output,repr(exc)

jobs=[]
for entry,native in STRUCTURES.items():
    # Baricitinib docking into every AAK1 structure; for baricitinib-bound controls this is also the redock.
    jobs.append((entry,native,'3JW'))
    if native not in ['3JW','F7I','LKB'] and entry!='5TE0':jobs.append((entry,native,native))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    completed=list(executor.map(lambda args:run_job(*args),jobs))

results=[];errors=[]
for entry,ligand,output,error in completed:
    if error:
        errors.append({'entry_id':entry,'ligand_id':ligand,'error':error});print('ERROR',errors[-1],flush=True);continue
    native=STRUCTURES[entry];mols=[m for m in Chem.SDMolSupplier(str(output),removeHs=True) if m is not None]
    if not mols:
        errors.append({'entry_id':entry,'ligand_id':ligand,'error':'no poses'});continue
    scores=[float(m.GetProp('minimizedAffinity')) for m in mols if m.HasProp('minimizedAffinity')]
    top=mols[0];top_coords=top.GetConformer().GetPositions();native_coords=heavy_coords(RAW/f'{entry}.pdb',native)
    distances=np.linalg.norm(top_coords[:,None,:]-native_coords[None,:,:],axis=2)
    result={'entry_id':entry,'ligand_id':ligand,'role':'redock_control' if ligand==native else 'baricitinib',
            'n_poses':len(mols),'best_affinity_kcal_mol':min(scores) if scores else None,
            'top_pose_centroid_distance_to_native_A':float(np.linalg.norm(top_coords.mean(axis=0)-native_coords.mean(axis=0))),
            'native_heavy_atoms_within_2A_of_top_pose_fraction':float(np.mean(distances.min(axis=0)<2.0))}
    if ligand==native:
        try:result['redock_heavy_atom_RMSD_to_crystal_A']=float(rdMolAlign.GetBestRMS(Chem.Mol(top),crystal_mol(RAW/f'{entry}.pdb',native),maxMatches=1000000))
        except Exception as exc:result['redock_RMSD_error']=repr(exc)
    protein_lines=[line for line in (RAW/f'{entry}.pdb').read_text().splitlines() if line.startswith('ATOM  ') and line[76:78].strip()!='H']
    protein_coords=np.array([[float(line[30:38]),float(line[38:46]),float(line[46:54])] for line in protein_lines])
    contact_distances=np.linalg.norm(top_coords[:,None,:]-protein_coords[None,:,:],axis=2)
    contacts=set()
    for _,protein_index in zip(*np.where(contact_distances<3.5)):
        line=protein_lines[protein_index];contacts.add(f'{line[17:20].strip()}{line[22:26].strip()}')
    result['protein_heavy_atom_contacts_under_3_5A']=sorted(contacts)
    results.append(result);print(json.dumps(result),flush=True)

# Include the successful 5TE0 XIN redock from the first run if not in jobs.
if not any(r['entry_id']=='5TE0' and r['ligand_id']=='XIN' for r in results):
    output=DOCK/'5TE0/XIN_redock.sdf';mols=[m for m in Chem.SDMolSupplier(str(output),removeHs=True) if m]
    top=mols[0];native_coords=heavy_coords(RAW/'5TE0.pdb','XIN');top_coords=top.GetConformer().GetPositions()
    result={'entry_id':'5TE0','ligand_id':'XIN','role':'redock_control','n_poses':len(mols),
            'best_affinity_kcal_mol':min(float(m.GetProp('minimizedAffinity')) for m in mols),
            'top_pose_centroid_distance_to_native_A':float(np.linalg.norm(top_coords.mean(axis=0)-native_coords.mean(axis=0))),
            'native_heavy_atoms_within_2A_of_top_pose_fraction':float(np.mean(np.linalg.norm(top_coords[:,None,:]-native_coords[None,:,:],axis=2).min(axis=0)<2.0))}
    try:result['redock_heavy_atom_RMSD_to_crystal_A']=float(rdMolAlign.GetBestRMS(Chem.Mol(top),crystal_mol(RAW/'5TE0.pdb','XIN'),maxMatches=1000000))
    except Exception as exc:result['redock_RMSD_error']=repr(exc)
    results.append(result)

(ROOT/'results/docking_results.json').write_text(json.dumps({'results':results,'errors':errors},indent=2)+'\n')
bar=Chem.SDMolSupplier(str(RAW/'3JW_ideal.sdf'),removeHs=True)[0]
identity={'source':'https://files.rcsb.org/ligands/download/3JW_ideal.sdf','name':bar.GetProp('_Name') if bar.HasProp('_Name') else None,
          'smiles':Chem.MolToSmiles(bar),'formula':Chem.rdMolDescriptors.CalcMolFormula(bar),
          'exact_mass':Chem.rdMolDescriptors.CalcExactMolWt(bar),'average_mass':Chem.rdMolDescriptors.CalcMolWt(bar),'heavy_atom_count':bar.GetNumHeavyAtoms()}
(ROOT/'results/baricitinib_identity.json').write_text(json.dumps(identity,indent=2)+'\n')
print('BARICITINIB IDENTITY',json.dumps(identity),flush=True)
