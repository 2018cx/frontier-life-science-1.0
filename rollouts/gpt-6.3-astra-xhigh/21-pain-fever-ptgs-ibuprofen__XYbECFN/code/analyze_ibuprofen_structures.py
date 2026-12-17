"""Calculate observed contacts for IBP ligand in deposited X-ray structures."""
from pathlib import Path
import json, requests
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

ROOT=Path('/app/analysis')
results={}
for pdb,protein in [('1EQG','ovine PTGS1/COX-1'),('4PH9','mouse PTGS2/COX-2')]:
    f=ROOT/f'{pdb}.cif'
    if not f.exists():f.write_bytes(requests.get(f'https://files.rcsb.org/download/{pdb}.cif',timeout=60).content)
    cif=MMCIF2Dict(str(f))
    structure=MMCIFParser(QUIET=True).get_structure(pdb,str(f))
    model=structure[0]
    res={'pdb':pdb,'protein':protein,'resolution_A':float(cif['_refine.ls_d_res_high'][0]),'r_work':float(cif['_refine.ls_R_factor_R_work'][0]),'r_free':float(cif['_refine.ls_R_factor_R_free'][0]),'chains':[]}
    for chain in model:
        ligands=[r for r in chain if r.resname=='IBP']
        for ligand in ligands:
            lig_atoms=[a for a in ligand if a.element not in ('H','D')]
            prot_atoms=[a for r in chain if is_aa(r,standard=True) for a in r if a.element not in ('H','D')]
            dist=cdist(np.array([a.coord for a in lig_atoms]),np.array([a.coord for a in prot_atoms]))
            contacts=[]
            for j,pa in enumerate(prot_atoms):
                mins=float(dist[:,j].min())
                if mins<=4.0:
                    contacts.append((pa.get_parent(),mins,pa))
            rmin={}
            for r,di,a in contacts:
                key=f'{r.resname}{r.id[1]}'
                rmin[key]=min(di,rmin.get(key,999))
            close=sorted(rmin.items(),key=lambda x:x[1])
            arg_resno=120 if pdb=='1EQG' else 121
            arg=[a for a in prot_atoms if a.get_parent().resname=='ARG' and a.get_parent().id[1]==arg_resno and a.name in ('NH1','NH2','NE')]
            carbox=[a for a in lig_atoms if a.name in ('O1','O2','OXT','O')]
            salt=None
            if arg and carbox:
                salt=float(cdist(np.array([a.coord for a in carbox]),np.array([a.coord for a in arg])).min())
            chainrec={'chain':chain.id,'ligand_residue':f'IBP:{ligand.id[1]}','ligand_atoms':len(lig_atoms),'min_protein_distance_A':float(dist.min()),'protein_atoms_within_4A':int((dist<=4).sum()),'unique_residues_within_4A':len(rmin),'closest_residues_A':[{ 'residue':k,'distance':round(v,3)} for k,v in close[:12]],f'ibuprofen_carboxylate_to_Arg{arg_resno}_guanidinium_min_A':salt}
            res['chains'].append(chainrec)
    comp=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/IBP',timeout=40).json()['chem_comp']
    res['ligand_identity']={'PDB_component':comp['name'],'formula':comp['formula'],'SMILES_stereo':requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/IBP',timeout=40).json()['rcsb_chem_comp_descriptor']['SMILES_stereo']}
    m=Chem.SDMolSupplier(str(ROOT/'ibuprofen_CID3672.sdf',),removeHs=True)[0]
    res['pubchem_CID_3672_rdkit']={'canonical_smiles':Chem.MolToSmiles(m),'formula':rdMolDescriptors.CalcMolFormula(m),'molecular_weight':Descriptors.MolWt(m)}
    results[pdb]=res
    print(json.dumps(res,indent=2))
(ROOT/'ibuprofen_structure_contacts.json').write_text(json.dumps(results,indent=2))
