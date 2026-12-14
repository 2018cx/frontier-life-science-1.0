import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch, PDBIO, PDBParser, Select, Superimposer
from Bio.PDB.Polypeptide import is_aa
from rdkit import Chem
from rdkit.Chem import rdMolAlign

ROOT=Path('analysis/docking'); OUT=Path('analysis/results'); OUT.mkdir(exist_ok=True)
parser=PDBParser(QUIET=True)
prep=json.loads((ROOT/'preparation_summary.json').read_text())


class LigandOnly(Select):
    def __init__(self, ligand_id): self.ligand_id=ligand_id
    def accept_residue(self,residue): return residue.resname==self.ligand_id and residue.get_parent().id=='A'


def ligand_pdb_mol(pdb_id,ligand_id):
    structure=parser.get_structure(pdb_id,ROOT/f'{pdb_id}.pdb')
    handle=io.StringIO(); io_pdb=PDBIO();io_pdb.set_structure(structure);io_pdb.save(handle,LigandOnly(ligand_id));handle.seek(0)
    mol=Chem.MolFromPDBBlock(handle.read(),removeHs=False,sanitize=False)
    if mol is None: raise ValueError('Could not parse ligand PDB')
    return mol


def contacts(pdb_id,mol):
    structure=parser.get_structure(pdb_id,ROOT/f'{pdb_id}_protein.pdb')
    protein_atoms=[a for a in structure.get_atoms() if a.element!='H' and a.get_parent().id[0]==' ']
    search=NeighborSearch(protein_atoms)
    rows=[];hbonds=[]
    for atom in mol.GetAtoms():
        if atom.GetSymbol()=='H': continue
        coord=np.array(mol.GetConformer().GetAtomPosition(atom.GetIdx()))
        near=search.search(coord,4.0)
        for protein_atom in near:
            distance=float(np.linalg.norm(coord-protein_atom.coord))
            residue=protein_atom.get_parent()
            rows.append({'residue':f'{residue.resname}{residue.id[1]}','protein_atom':protein_atom.name,'ligand_atom_index':atom.GetIdx(),'ligand_atom_symbol':atom.GetSymbol(),'distance_A':distance})
        if atom.GetSymbol() in ['N','O']:
            for protein_atom in search.search(coord,3.5):
                if protein_atom.element in ['N','O']:
                    distance=float(np.linalg.norm(coord-protein_atom.coord));residue=protein_atom.get_parent()
                    hbonds.append({'residue':f'{residue.resname}{residue.id[1]}','protein_atom':protein_atom.name,'protein_element':protein_atom.element,'ligand_atom_index':atom.GetIdx(),'ligand_element':atom.GetSymbol(),'distance_A':distance})
    return pd.DataFrame(rows),pd.DataFrame(hbonds)


def pose_table(path):
    supplier=Chem.SDMolSupplier(str(path),removeHs=False,sanitize=False)
    rows=[]
    for index,mol in enumerate(supplier):
        if mol is None: continue
        rows.append({'pose':index+1,'minimized_affinity_kcal_mol':float(mol.GetProp('minimizedAffinity'))})
    return pd.DataFrame(rows)


def redock_rmsd(pdb_id,ligand_id,docked_sdf):
    reference=ligand_pdb_mol(pdb_id,ligand_id)
    docked=[m for m in Chem.SDMolSupplier(str(docked_sdf),removeHs=False,sanitize=False) if m is not None][0]
    error=''
    try:
        ref_copy=Chem.Mol(reference); dock_copy=Chem.Mol(docked)
        for molecule in [ref_copy,dock_copy]:
            for bond in molecule.GetBonds():
                bond.SetBondType(Chem.BondType.SINGLE);bond.SetIsAromatic(False)
            for atom in molecule.GetAtoms():
                atom.SetIsAromatic(False);atom.SetNoImplicit(True)
        rmsd=rdMolAlign.GetBestRMS(ref_copy,dock_copy)
    except Exception as exception:
        rmsd=None;error=str(exception)
    return rmsd,error


def align_receptors(reference_id,moving_id):
    ref=parser.get_structure(reference_id,ROOT/f'{reference_id}_protein.pdb')
    mov=parser.get_structure(moving_id,ROOT/f'{moving_id}_protein.pdb')
    ref_atoms=[a for a in ref.get_atoms() if a.name=='CA' and a.get_parent().id[0]==' ']
    mov_atoms=[a for a in mov.get_atoms() if a.name=='CA' and a.get_parent().id[0]==' ']
    mov_by_res={a.get_parent().id[1]:a for a in mov_atoms}
    pairs=[(a,mov_by_res[a.get_parent().id[1]]) for a in ref_atoms if a.get_parent().id[1] in mov_by_res]
    sup=Superimposer();sup.set_atoms([p[0] for p in pairs],[p[1] for p in pairs]);return sup.rotran,sup.rms,len(pairs)


summary={}; all_poses=[]; all_contacts=[]; all_hbonds=[]
for pdb_id,control,control_id in [('4R6E','3JD_control','3JD'),('1UK1','FRQ_control','FRQ')]:
    for ligand in ['cvl218_freebase','cvl218_protonated',control]:
        sdf=ROOT/f'{ligand}_{pdb_id}.sdf';log=ROOT/f'{ligand}_{pdb_id}.log'
        if not sdf.exists() or sdf.stat().st_size==0: continue
        table=pose_table(sdf);table['structure']=pdb_id;table['ligand']=ligand;all_poses.append(table)
        mols=[m for m in Chem.SDMolSupplier(str(sdf),removeHs=False,sanitize=False) if m is not None]
        if not mols: continue
        contact_df,hbond_df=contacts(pdb_id,mols[0]);contact_df['structure']=pdb_id;contact_df['ligand']=ligand;hbond_df['structure']=pdb_id;hbond_df['ligand']=ligand
        all_contacts.append(contact_df);all_hbonds.append(hbond_df)
        key=f'{ligand}_{pdb_id}'
        summary[key]={'n_poses':len(mols),'best_affinity':float(table.iloc[0]['minimized_affinity_kcal_mol']),'top_pose_unique_contacts':contact_df['residue'].nunique(),'top_pose_hbond_candidates':len(hbond_df)}
        if ligand==control:
            rmsd,error=redock_rmsd(pdb_id,control_id,sdf);summary[key]['redock_heavy_atom_rmsd_A']=rmsd;summary[key]['redock_error']=error

poses=pd.concat(all_poses,ignore_index=True);poses.to_csv(OUT/'docking_poses.csv',index=False)
pd.concat(all_contacts,ignore_index=True).to_csv(OUT/'docking_contacts.csv',index=False)
pd.concat(all_hbonds,ignore_index=True).to_csv(OUT/'docking_hbond_candidates.csv',index=False)

ref_mol=[m for m in Chem.SDMolSupplier(str(ROOT/'cvl218_freebase_4R6E.sdf'),removeHs=False,sanitize=False) if m is not None][0]
mov_mol=[m for m in Chem.SDMolSupplier(str(ROOT/'cvl218_freebase_1UK1.sdf'),removeHs=False,sanitize=False) if m is not None][0]
rotran,rmsd,n_pairs=align_receptors('4R6E','1UK1')
mov_conf=mov_mol.GetConformer()
for index in range(mov_mol.GetNumAtoms()):
    point=np.array(mov_conf.GetAtomPosition(index));new=rotran[0]@point+rotran[1];mov_conf.SetAtomPosition(index,new.tolist())
ensemble_rmsd=rdMolAlign.GetBestRMS(Chem.RemoveHs(ref_mol),Chem.RemoveHs(mov_mol))
summary['ensemble']={'receptor_CA_rmsd_A':float(rmsd),'aligned_CA_pairs':int(n_pairs),'cvl218_top_pose_rmsd_after_receptor_alignment_A':float(ensemble_rmsd)}
(OUT/'docking_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print('\nTop poses')
print(poses[poses.pose==1].to_string(index=False))
print('\nTop-pose H-bond candidates')
print(pd.concat(all_hbonds,ignore_index=True).sort_values('distance_A').groupby(['structure','ligand']).head(20).to_string(index=False))
