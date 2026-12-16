"""Compare matched human MYH7 motor-domain structures.

31GZ (no small-molecule ligand), 31GY (omecamtiv ligand), and 9GZ2
(mavacamten ligand) have the same resolved residue range and are used as a
matched structural control.  Coordinates are superposed on common C-alpha
atoms; no entry title or publication claim is used in the calculations.
"""
from Bio.PDB import MMCIFParser, Superimposer
import numpy as np, pandas as pd, json, os
from collections import OrderedDict
DATA='/app/data/pdb'; OUT='/app/data'

def load(sid):
    s=MMCIFParser(QUIET=True).get_structure(sid,f'{DATA}/{sid}.cif')
    return next(iter(s))

def chain_res(model,chain='A'):
    return OrderedDict((r.id[1],r) for r in model[chain] if r.id[0]==' ')

def ca(res): return res['CA'].coord

def superpose(ref, mov, positions=None):
    if positions is None: positions=sorted(set(ref)&set(mov))
    a=[ref[p]['CA'] for p in positions if 'CA' in ref[p] and 'CA' in mov[p]]
    b=[mov[p]['CA'] for p in positions if 'CA' in ref[p] and 'CA' in mov[p]]
    sup=Superimposer(); sup.set_atoms(a,b)
    return sup,positions,sup.rms

def clone_coords(model):
    # return residue->all atom coords after applying a superposition transform
    return model

def all_atom_rmsd(ref,mov,positions,transform=None):
    vals=[]
    for p in positions:
        if p not in ref or p not in mov: continue
        ra=ref[p]; rb=mov[p]
        # compare corresponding atom names only
        for an in set(a.get_name() for a in ra) & set(a.get_name() for a in rb):
            x=ra[an].coord
            y=rb[an].coord
            if transform is not None:
                y=np.dot(y,transform[0])+transform[1]
            vals.append((x,y))
    if not vals: return np.nan
    x=np.array([v[0] for v in vals]); y=np.array([v[1] for v in vals])
    return float(np.sqrt(((x-y)**2).sum(axis=1).mean()))

models={sid:chain_res(load(sid),'A') for sid in ['31GZ','31GY','9GZ2','9I8P']}
rows=[]
for a,b in [('31GZ','9GZ2'),('31GZ','31GY'),('31GY','9GZ2'),('31GZ','9I8P')]:
    ref=models[a]; mov=models[b]
    common=sorted(set(ref)&set(mov))
    sup,pos,rms=superpose(ref,mov,common)
    # apply transform to a copy of movable model for local calculations
    # Bio.PDB transform is rotation, translation
    rot,tran=sup.rotran
    # local contact residues from mavacamten contact table
    contact=[164,167,168,666,710,711,712,713,721,722,770,774]
    local=[p for p in contact if p in ref and p in mov]
    disp=np.array([np.linalg.norm(ca(ref[p])- (np.dot(ca(mov[p]),rot)+tran)) for p in local])
    rows.append({'reference':a,'moving':b,'n_common_residues':len(pos),'global_CA_RMSD_A':float(rms),
                 'pocket_CA_RMSD_A':float(np.sqrt(np.mean(disp**2))),
                 'n_pocket_residues':len(local),
                 'pocket_CA_mean_displacement_A':float(np.mean(disp)),
                 'pocket_CA_max_displacement_A':float(np.max(disp))})
    # all atom RMSD for pocket, after transform
    vals=[]
    for p in local:
        for an in set(x.get_name() for x in ref[p]) & set(x.get_name() for x in mov[p]):
            x=ref[p][an].coord; y=np.dot(mov[p][an].coord,rot)+tran
            vals.append(np.linalg.norm(x-y))
    rows[-1]['pocket_all_atom_mean_displacement_A']=float(np.mean(vals))
    rows[-1]['pocket_all_atom_max_displacement_A']=float(np.max(vals))
    # distances for individual pocket residues
    for p in local:
        rows.append({'reference':a,'moving':b,'residue':p,'CA_displacement_A':float(np.linalg.norm(ca(ref[p])-(np.dot(ca(mov[p]),rot)+tran)))})
res=pd.DataFrame(rows)
res.to_csv(OUT+'/structure_comparison.tsv',sep='\t',index=False)
print(res[res.reference.notna() & res.residue.isna()].to_string(index=False))
print('\nPer-residue')
print(res[res.residue.notna()].to_string(index=False))
