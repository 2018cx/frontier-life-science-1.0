#!/usr/bin/env python3
"""Summarize raw PubChem PKLR micrographs/assays and structural evidence for mitapivat."""
import json, pathlib, re, gzip
import pandas as pd, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
OUT=pathlib.Path('/app/analysis'); DATA=pathlib.Path('/app/data')

# Drug identity: compare PubChem, RCSB created component, experimental ligand formula.
# PDB files contain _chem_comp.id=WV2, formula C24 H26 N4 O3 S, canonical SMILES and InChIKey.
pc=json.load(open(DATA/'pubchem_mitapivat.json'))['properties']['PropertyTable']['Properties'][0]
sdf=open(DATA/'mitapivat_3d.sdf').read()
wv2=open(DATA/'WV2.cif').read()
def field(block, name):
    for l in block.splitlines():
        if l.strip().startswith(name): return l
    return ''
print('PubChem title/formula/CID:',pc['Title'],pc['MolecularFormula'],pc['CID'])
print('PubChem InChIKey:',pc['InChIKey'])
for q in ['_chem_comp.name','WV2 InChIKey','WV2 SMILES_CANONICAL','_chem_comp.formula']:
    print(q, [l for l in wv2.splitlines() if q in l][:2])
# SDF formula and InChIKey via RDKit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, Descriptors
supp=Chem.SDMolSupplier(str(DATA/'mitapivat_3d.sdf'),removeHs=False)
m=[x for x in supp if x][0]
print('PubChem 3D SDF formula/InChIKey/heavy_atoms:',rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(m)),Chem.MolToInchiKey(m),Chem.RemoveHs(m).GetNumHeavyAtoms())

# Micrographs / PKLR activation measurement rows identified in PubChem PKLR target and rule out off-target attribution.
for aid in [1696504,2061040]:
    d=json.load(open(DATA/f'pubchem_assay_{aid}_mitapivat.json'))['PC_AssaySubmit']
    a=d['assay']['descr']
    print('\nAID',aid,'|',a['name'])
    print(' source:',a.get('aid_source',{}).get('db',{}).get('name'),'| target record:',a.get('target'))
    print(' protocol fields:',a.get('description'))
    # collect numeric endpoint from data block, preserving raw values/units
    for row in d['data']:
        vals={x['tid']:x['value'] for x in row['data']}
        print(' raw data row sieving=',row['sid'],'outcome=',row['outcome'],'fields=',vals)

# Quantify all PKLR annotations and comparison to other isoforms using current structures.
# Find the closest interatomic distances of key active/regulatory and ligand site residues.
for p in ['8XFD','9WDO']:
    with gzip.open(DATA/'pdb'/f'{p}.cif.gz','rt') as f:d=MMCIF2Dict(f)
    keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id','_atom_site.auth_seq_id','_atom_site.auth_asym_id','_atom_site.label_comp_id','_atom_site.label_atom_id','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z']
    lig=[]; prot=[]
    for vals in zip(*[d[k] for k in keys]):
        g,e,s,a,ch,c,an,x,y,z=vals; xyz=np.array([float(x),float(y),float(z)])
        if g=='HETATM' and c=='WV2': lig.append(xyz)
        if g=='ATOM' and e=='1': prot.append((int(s),int(a),ch,c,an,xyz))
    for target in [354,397,433,440,479,490,510]:
        ds=[(np.linalg.norm(np.array(lig)-xyz,axis=1).min(),s,ch,c,an) for s,a,ch,c,an,xyz in prot if a==target]
        if ds: print('ligand proximity',p,target,'min=',round(min(ds)[0],2),'seq=',min(ds)[1:])
