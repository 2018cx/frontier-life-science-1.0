#!/usr/bin/env python3
"""Residue-level contacts for exact migalastat (CCD DGJ) in GLA structures."""
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
import numpy as np, pandas as pd, json, os

OUT='/app/analysis/results'
os.makedirs(OUT,exist_ok=True)
parser=MMCIFParser(QUIET=True)

def is_protein(res):
    return res.id[0]==' ' and res.resname not in {'HOH'}

def atom_key(a):
    return f"{a.get_parent().resname}:{a.get_parent().id[1]}:{a.name}"

all_contacts=[]; all_res=[]; all_water=[]
for eid in ['3S5Y','3TV8']:
    s=parser.get_structure(eid,f'/app/analysis/raw/rcsb_cif/{eid}.cif')
    model=s[0]
    atoms=[a for a in model.get_atoms()]
    ns=NeighborSearch(atoms)
    for chain in model:
        for lig in chain:
            if lig.resname!='DGJ': continue
            lig_atoms=[a for a in lig.get_atoms() if a.element!='H']
            # protein contacts in the entire model, but record chain
            seen=set(); residue_rows=[]
            for la in lig_atoms:
                for pa in ns.search(la.coord,4.0,level='A'):
                    pr=pa.get_parent()
                    if not is_protein(pr): continue
                    key=(chain.id,lig.id[1],pr.get_parent().id,pr.id[1],pr.resname,la.name,pa.name)
                    d=float(np.linalg.norm(la.coord-pa.coord))
                    if key in seen: continue
                    seen.add(key)
                    all_contacts.append(dict(entry=eid,ligand_chain=chain.id,ligand_resid=lig.id[1],
                        ligand_atom=la.name,ligand_element=la.element,protein_chain=pr.get_parent().id,
                        protein_resid=pr.id[1],protein_resname=pr.resname,protein_atom=pa.name,
                        protein_element=pa.element,distance_A=d,
                        polar_heavy=bool(la.element in {'N','O','S'} and pa.element in {'N','O','S'}),
                        polar_3p5=bool(la.element in {'N','O','S'} and pa.element in {'N','O','S'} and d<=3.5)))
            # residue minimum distances
            for pr in model.get_residues():
                if not is_protein(pr): continue
                ds=[]
                for la in lig_atoms:
                    for pa in pr.get_atoms():
                        if pa.element=='H': continue
                        ds.append(float(np.linalg.norm(la.coord-pa.coord)))
                if ds and min(ds)<=4.0:
                    all_res.append(dict(entry=eid,ligand_chain=chain.id,ligand_resid=lig.id[1],
                        protein_chain=pr.get_parent().id,protein_resid=pr.id[1],protein_resname=pr.resname,
                        min_distance_A=min(ds)))
            # water bridges: same water within 3.5 A of ligand polar atom and protein polar atom
            for wr in model.get_residues():
                if wr.resname!='HOH': continue
                for wa in wr.get_atoms():
                    if wa.element!='O': continue
                    ld=[float(np.linalg.norm(wa.coord-la.coord)) for la in lig_atoms if la.element in {'N','O'}]
                    if not ld or min(ld)>3.5: continue
                    for pa in ns.search(wa.coord,3.5,level='A'):
                        pr=pa.get_parent()
                        if not is_protein(pr) or pa.element not in {'N','O','S'}: continue
                        all_water.append(dict(entry=eid,ligand_chain=chain.id,ligand_resid=lig.id[1],
                            water_chain=wr.get_parent().id,water_resid=wr.id[1],protein_chain=pr.get_parent().id,
                            protein_resid=pr.id[1],protein_resname=pr.resname,protein_atom=pa.name,
                            ligand_water_min_A=min(ld),water_protein_A=float(np.linalg.norm(wa.coord-pa.coord))))

pd.DataFrame(all_contacts).to_csv(f'{OUT}/migalastat_atom_contacts.tsv',sep='\t',index=False)
pd.DataFrame(all_res).to_csv(f'{OUT}/migalastat_residue_contacts.tsv',sep='\t',index=False)
pd.DataFrame(all_water).to_csv(f'{OUT}/migalastat_water_bridges.tsv',sep='\t',index=False)

for eid in ['3S5Y','3TV8']:
  c=pd.DataFrame(all_contacts); c=c[c.entry==eid]
  print('\n###',eid)
  for (lc,lr) in c[['ligand_chain','ligand_resid']].drop_duplicates().itertuples(index=False):
    x=c[(c.ligand_chain==lc)&(c.ligand_resid==lr)]
    # keep contacts to the corresponding protein chain, and flag cross-chain contacts
    same=x[x.protein_chain==lc]
    print('ligand',lc,lr,'all contact residues',sorted(set(zip(x.protein_chain,x.protein_resid,x.protein_resname))))
    print('same-chain contact residues',sorted(set(zip(same.protein_chain,same.protein_resid,same.protein_resname))))
    print('polar <=3.5 A')
    print(x[x.polar_3p5][['ligand_atom','protein_chain','protein_resid','protein_resname','protein_atom','distance_A']].sort_values(['protein_resid','distance_A']).to_string(index=False))
