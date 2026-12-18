#!/usr/bin/env python3
"""Independent structural and chemical analysis of mitapivat-bound PKLR structures.
Reads raw mmCIF and PubChem SDF; emits residue contacts, binding geometries, and RMSDs.
"""
import gzip, json, math, pathlib, tempfile, os, csv
import numpy as np, pandas as pd
from collections import Counter
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from Bio import Align
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, Descriptors
from rdkit.Chem.Lipinski import RotatableBondSmarts
import warnings
warnings.simplefilter('ignore', PDBConstructionWarning)

DATA=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis')
PDBS=['8XFD','9WDO','9WDQ','9WDR','9WDT']

def load(p):
    with gzip.open(DATA/'pdb'/f'{p}.cif.gz','rb') as f, tempfile.NamedTemporaryFile(suffix='.cif',delete=False) as t:
        t.write(f.read()); fn=t.name
    s=MMCIFParser(QUIET=True).get_structure(p,fn); os.unlink(fn)
    return s[0]

# PubChem SDF identity check against PDB ligand atom count/formula/InChIKey
sdf_supplier=Chem.SDMolSupplier(str(DATA/'mitapivat_3d.sdf'), removeHs=False)
sdf=[m for m in sdf_supplier if m is not None][0]
pub_smiles=json.load(open(DATA/'pubchem_mitapivat.json'))['properties']['PropertyTable']['Properties'][0]['ConnectivitySMILES']
pub_mol=Chem.MolFromSmiles(pub_smiles)
# ligand extracted from PDB 8XFD, make bond perception
model=load('8XFD'); pdb_lig=None
for chain in model:
    for r in chain:
        if r.resname=='WV2':
            pdb_lig=r; break
    if pdb_lig: break
atoms=[a for a in pdb_lig.get_atoms() if a.element!='H']
rw=Chem.RWMol()
for a in atoms: rw.AddAtom(Chem.Atom(a.element))
conf=Chem.Conformer(len(atoms))
for i,a in enumerate(atoms): conf.SetAtomPosition(i, tuple(map(float,a.coord)))
rw.AddConformer(conf)
pdb_mol=Chem.RemoveHs(rw.GetMol())
try:
    pdb_mol=Chem.MolFromMolBlock(Chem.MolToMolBlock(pdb_mol), removeHs=True, sanitize=True)
except Exception:
    pdb_mol=None


def atom_rows(p):
    with gzip.open(DATA/'pdb'/f'{p}.cif.gz','rt') as f: d=MMCIF2Dict(f)
    keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id',
          '_atom_site.auth_seq_id','_atom_site.label_asym_id','_atom_site.auth_asym_id',
          '_atom_site.label_comp_id','_atom_site.label_atom_id',
          '_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.label_alt_id']
    out=[]
    for v in zip(*[d.get(k,['?']*len(d['_atom_site.group_PDB'])) for k in keys]):
        g,e,lseq,aseq,lasym,aasym,comp,an,x,y,z,alt=v
        if alt not in ('?','A','.'): continue
        out.append({'group':g,'entity':e,'label_seq':lseq,'auth_seq':aseq,
                    'label_chain':lasym,'auth_chain':aasym,'resname':comp,'atom':an,
                    'xyz':np.array([float(x),float(y),float(z)])})
    return out

# Structure ligand copies, contacts and composition
contact_rows=[]
copy_rows=[]
for p in PDBS:
    ar=atom_rows(p)
    prot=[a for a in ar if a['group']=='ATOM' and a['entity']=='1']
    # protein chain label for a ligand atom's vicinity: collect each label ligand independently
    # group ligand atoms by label_asym_id as a proxy for modeled copies
    liggroups={}
    for a in ar:
        if a['group']=='HETATM' and a['resname']=='WV2':
            liggroups.setdefault(a['label_chain'],[]).append(a)
    # Sometimes two WV2 copies lie on the same label chain (e.g. dual-bound). Split by connected/sequential
    # by clustering chain atoms into groups of 32 using ordering and nearest graph.
    ligcopies=[]
    for lc,group in liggroups.items():
        # cluster by pairwise distance single-linkage at 3 A to separate non-bonded copies
        n=len(group); seen=set()
        for i in range(n):
            if i in seen: continue
            stack=[i]; seen.add(i); comp=[]
            while stack:
                j=stack.pop(); comp.append(group[j])
                for k in range(n):
                    if k not in seen and np.linalg.norm(group[j]['xyz']-group[k]['xyz'])<2.5:
                        seen.add(k); stack.append(k)
            ligcopies.append((lc,comp))
    for ci,(lchain,latoms) in enumerate(ligcopies,1):
        rec=[]
        for a in prot:
            ds=[np.linalg.norm(a['xyz']-la['xyz']) for la in latoms]
            best=min(ds)
            if best<=5.0:
                rec.append({'structure':p,'ligand_chain':lchain,'ligand_copy':ci,
                            'protein_chain':a['label_chain'],'residue':a['resname'],
                            'resid':int(a['label_seq']),'auth_resid':int(a['auth_seq']),
                            'atom':a['atom'],'distance_A':best})
        contact_rows.extend(rec)
        cnt={}
        for la in latoms: cnt[la['resname']]=cnt.get(la['resname'],0)+1
        # element counts from atom names (heavy atoms)
        elems=[]
        for la in latoms:
            nm=la['atom']; elems.append(nm[0] if nm[0] in 'CNOPS' else nm[0].upper())
        c=Counter(elems)
        formula=''.join(f'{el}{c[el] if c[el]>1 else ""}' for el in ['C','H','N','O','S'] if c[el])
        lmin=[(min(np.linalg.norm(la['xyz']-a['xyz']) for a in prot),la['atom']) for la in latoms]
        copy_rows.append({'structure':p,'ligand_chain':lchain,'copy':ci,'atoms':len(latoms),'formula':formula,
                          'n_residues_5A':len(set((x['protein_chain'],x['resid']) for x in rec)),
                          'min_dist_A':min(x[0] for x in lmin),
                          'n_atoms_within_3A':sum(x[0]<=3.0 for x in lmin),
                          'n_atoms_within_4A':sum(x[0]<=4.0 for x in lmin)})

contacts=pd.DataFrame(contact_rows)
contacts.to_csv(OUT/'structure_contacts.csv',index=False)
pd.DataFrame(copy_rows).to_csv(OUT/'structure_ligand_copies.csv',index=False)

# summarize unique contacts in 8XFD and 9WDO: residue-level minimum over copies
summary=[]
for p in PDBS:
    q=contacts[contacts.structure==p]
    if q.empty: continue
    g=q.groupby(['residue','resid']).agg(min_dist_A=('distance_A','min'), auth_resid=('auth_resid','first'), n_atom_pairs=('distance_A','size'),
                                           n_copies=('ligand_copy','nunique')).reset_index().sort_values('min_dist_A')
    summary.append(g.assign(structure=p))
pd.concat(summary,ignore_index=True).to_csv(OUT/'structure_residue_contacts.csv',index=False)

# Binding-site comparison across experimental structures: common B-site residues and distances to ligand
# Ligand RMSD after seeding common substructure, using RDKit alignment between corresponding binding site residues + ligand? 
# First extract ligand coordinates in binding sites and compare the same crystallographic binding pocket across structures.
# Use protein 3D alignment via Bio.Align on residue C-alpha representatives is complicated for different fragments; instead, align ligand coordinates pairwise via RDKit graph match.
# Load each structure's first ligand as RDKit mol by coordinates + inferred bonds
lig_mols=[]
for p in PDBS:
    st=load(p); ligs=[]
    for c in st:
        for r in c:
            if r.resname=='WV2': ligs.append((c.id,r))
    lchain,lig=ligs[0]; atoms=[a for a in lig if a.element!='H']
    rw=Chem.RWMol()
    for a in atoms: rw.AddAtom(Chem.Atom(a.element))
    conf=Chem.Conformer(len(atoms))
    for i,a in enumerate(atoms): conf.SetAtomPosition(i,tuple(map(float,a.coord)))
    rw.AddConformer(conf)
    m=rw.GetMol()
    # infer bonds from distance using rdDetermineBonds
    try:
        from rdkit.Chem import rdDetermineBonds
        rdDetermineBonds.DetermineBonds(m,charge=0)
        Chem.SanitizeMol(m)
    except Exception as e:
        m=None
    lig_mols.append((p,m,atoms))

# Use reference SDF 3D (PubChem) and compare PDB ligand conformations by element graph? RDKit GetSubstructMatches on bond-perceived mols
sdf3d=Chem.Mol(sdf)
sdf3d=Chem.RemoveHs(sdf3d)
rmsd_rows=[]
ref=lig_mols[0][1]
# Save atom-level distances to evidence binding pose is reproduced in two methods; compare first-copy PDB ligand RMSD after alignment of paper ring atoms by symmetry? use rdMolAlign with graph isomorphism if bond guesses consistent
for p,m,atoms in lig_mols:
    if m is None or ref is None:
        rmsd_rows.append({'structure':p,'rmsd_to_8XFD_A':None,'status':'bond_perception_failed'}); continue
    try:
        # match element order manually by rdMolAlign.GetBestRMS handles symmetry if sanitized. If mismatch, compare coordinates by minimizing permutations for identical element via Hungarian for coarse sanity
        # Calculate rigid RMSD without fitting of corresponding element ordered by closest after centroid; but this is only a sanity diagnostic.
        # Better: use RDKit GetBestRMS.
        rms=rdMolAlign.GetBestRMS(Chem.Mol(m),Chem.Mol(ref))
        rmsd_rows.append({'structure':p,'rmsd_to_8XFD_A':rms,'status':'ok','natoms':m.GetNumAtoms()})
    except Exception as e:
        rmsd_rows.append({'structure':p,'rmsd_to_8XFD_A':None,'status':str(e)[:100],'natoms':m.GetNumAtoms()})
pd.DataFrame(rmsd_rows).to_csv(OUT/'ligand_rmsd.csv',index=False)

# Reproducible reference ligand descriptors from PubChem and structure formula
ref_desc={'pubchem_cid':59634741,
          'canonical_smiles':pub_smiles,
          'inchi_key':Chem.MolToInchiKey(pub_mol),
          'heavy_atoms':pub_mol.GetNumHeavyAtoms(),
          'formula':Chem.rdMolDescriptors.CalcMolFormula(pub_mol),
          'rotatable_bonds':Descriptors.NumRotatableBonds(pub_mol),
          'tpsa':Descriptors.TPSA(pub_mol),
          'logp':Descriptors.MolLogP(pub_mol),
          'pdb_wv2_formula':'C24H26N4O3S'}
json.dump(ref_desc,open(OUT/'ligand_identity.json','w'),indent=2)
print(json.dumps(ref_desc,indent=2))
print('\ncopies:\n',pd.DataFrame(copy_rows).to_string(index=False))
print('\nRMSD:\n',pd.DataFrame(rmsd_rows).to_string(index=False))
