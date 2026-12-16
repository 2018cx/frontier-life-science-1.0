#!/usr/bin/env python3
"""Compare migalastat-bound GLA with unbound controls and replicate ligand pose."""
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.Superimposer import Superimposer
from Bio.PDB.SASA import ShrakeRupley
import numpy as np, pandas as pd, copy, os
parser=MMCIFParser(QUIET=True)
RAW='/app/analysis/raw/rcsb_cif'; OUT='/app/analysis/results'
POCKET=[47,92,93,134,142,168,170,203,207,227,231]

def load(eid):
    return parser.get_structure(eid,f'{RAW}/{eid}.cif')[0]

def std_res(chain):
    return {r.id[1]:r for r in chain if r.id[0]==' '}

def atom_map(res, sidechain=False, ca=False):
    out={}
    for a in res.get_atoms():
        if a.element=='H': continue
        if ca and a.name!='CA': continue
        if sidechain and a.name in ('N','CA','C','O'): continue
        if a.get_altloc() not in (' ','A'): continue
        out[a.name]=a
    return out

def get_atom(res,name):
    return res[name] if name in res else None

def align(mobile,reference,residues=None):
    mr=std_res(mobile); rr=std_res(reference)
    ids=sorted(set(mr)&set(rr))
    if residues is not None: ids=[i for i in ids if i in residues]
    ma=[]; ra=[]
    for i in ids:
        a=get_atom(mr[i],'CA'); b=get_atom(rr[i],'CA')
        if a is None or b is None: continue
        ma.append(a); ra.append(b)
    sup=Superimposer(); sup.set_atoms(ra,ma); sup.apply(mobile.get_atoms())
    return sup.rms,len(ma),ids

def align_dimer(mobile,reference):
    ma=[]; ra=[]
    for chain_id in ['A','B']:
        mr=std_res(mobile[chain_id]); rr=std_res(reference[chain_id])
        for i in sorted(set(mr)&set(rr)):
            a=get_atom(mr[i],'CA'); b=get_atom(rr[i],'CA')
            if a is not None and b is not None:
                ma.append(a); ra.append(b)
    sup=Superimposer(); sup.set_atoms(ra,ma); sup.apply(mobile.get_atoms())
    return sup.rms,len(ma)

def coords(atoms):
    return np.array([a.coord for a in atoms],dtype=float)

def paired_rmsd(mobile,reference,residues,sidechain=False,ca=False):
    mr=std_res(mobile); rr=std_res(reference); x=[]; y=[]; details=[]
    for i in sorted(set(mr)&set(rr)):
        if residues is not None and i not in residues: continue
        am=atom_map(mr[i],sidechain,ca); ar=atom_map(rr[i],sidechain,ca)
        for name in sorted(set(am)&set(ar)):
            x.append(am[name].coord); y.append(ar[name].coord)
            details.append((i,name))
    if not x: return np.nan,0,details
    x=np.array(x); y=np.array(y)
    return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1)))),len(x),details

def protein_sasa(model):
    m=copy.deepcopy(model)
    for chain in list(m):
        for res in list(chain):
            if res.id[0]!=' ': chain.detach_child(res.id)
    sr=ShrakeRupley(); sr.compute(m,level='R')
    out={}
    for chain in m:
        for r in chain:
            out[(chain.id,r.id[1])]=float(r.sasa)
    return out

def get_ligand(model,chain_id):
    return next(r for r in model[chain_id] if r.resname=='DGJ')

models={e:load(e) for e in ['3S5Y','3TV8','3GXN','3HG2']}
# Ligand pose reproducibility after protein alignment
pose=[]
pairs=[('3S5Y','A','3S5Y','B'),('3TV8','A','3TV8','B'),('3S5Y','A','3TV8','A'),('3S5Y','B','3TV8','B')]
for e1,c1,e2,c2 in pairs:
    m1=copy.deepcopy(models[e1]); m2=copy.deepcopy(models[e2])
    rms,n,ids=align(m1[c1],m2[c2])
    l1=get_ligand(m1,c1); l2=get_ligand(m2,c2)
    a1={a.name:a for a in l1 if a.element!='H'}; a2={a.name:a for a in l2 if a.element!='H'}
    names=sorted(set(a1)&set(a2)); d=np.array([a1[k].coord-a2[k].coord for k in names])
    pose.append(dict(mobile=f'{e1}:{c1}',reference=f'{e2}:{c2}',protein_CA_rmsd_A=rms,n_CA=n,
                     ligand_heavy_rmsd_A=float(np.sqrt(np.mean(np.sum(d**2,axis=1)))),n_ligand_atoms=len(names)))
pd.DataFrame(pose).to_csv(f'{OUT}/migalastat_pose_reproducibility.tsv',sep='\t',index=False)
print('\nLigand pose reproducibility')
print(pd.DataFrame(pose).to_string(index=False))

# Structural comparisons. Each comparison uses a fresh mobile copy and chain A.
comparisons=[('3S5Y','3GXN','WT migalastat-bound vs apo; pH/space-group differ'),
             ('3S5Y','3HG2','WT migalastat-bound vs empty active site; pH/space-group differ'),
             ('3TV8','3HG2','D170A migalastat-bound vs WT empty active site; matched pH/space group, mutation confounds'),
             ('3GXN','3HG2','apo vs empty active-site control')]
rows=[]; perres=[]; sasa_rows=[]; dimer_rows=[]
sasa={e:protein_sasa(models[e]) for e in models}
for mob,ref,note in comparisons:
    for chain_id in ['A','B']:
        mobile=copy.deepcopy(models[mob]); reference=copy.deepcopy(models[ref])
        global_rms,nca,ids=align(mobile[chain_id],reference[chain_id])
        pocket_no170=[i for i in POCKET if i!=170]
        pocket_ca_rmsd,n_pca,_=paired_rmsd(mobile[chain_id],reference[chain_id],POCKET,ca=True)
        pocket_ca_no170_rmsd,_,_=paired_rmsd(mobile[chain_id],reference[chain_id],pocket_no170,ca=True)
        pocket_sc_rmsd,n_psc,_=paired_rmsd(mobile[chain_id],reference[chain_id],POCKET,sidechain=True)
        pocket_sc_no170_rmsd,n_psc2,_=paired_rmsd(mobile[chain_id],reference[chain_id],pocket_no170,sidechain=True)
        # local fit on pocket CA, then side-chain RMSD excluding residue 170
        mobile2=copy.deepcopy(models[mob]); reference2=copy.deepcopy(models[ref])
        local_fit,npfit,_=align(mobile2[chain_id],reference2[chain_id],set(pocket_no170))
        local_sc,_,_=paired_rmsd(mobile2[chain_id],reference2[chain_id],pocket_no170,sidechain=True)
        rows.append(dict(mobile=mob,reference=ref,chain=chain_id,note=note,global_CA_rmsd_A=global_rms,n_CA=nca,
                         pocket_CA_rmsd_A=pocket_ca_rmsd,pocket_CA_rmsd_excl170_A=pocket_ca_no170_rmsd,
                         pocket_sidechain_rmsd_A=pocket_sc_rmsd,pocket_sidechain_rmsd_excl170_A=pocket_sc_no170_rmsd,
                         n_pocket_sidechain_atoms=n_psc,pocket_local_fit_CA_rmsd_A=local_fit,
                         pocket_local_fit_sidechain_rmsd_excl170_A=local_sc,n_pocket_CA_fit=npfit))
        # per-residue CA displacement after global fit
        mr=std_res(mobile[chain_id]); rr=std_res(reference[chain_id])
        for i in sorted(set(mr)&set(rr)):
            a=get_atom(mr[i],'CA'); b=get_atom(rr[i],'CA')
            if a is not None and b is not None:
                perres.append(dict(mobile=mob,reference=ref,chain=chain_id,residue=i,CA_displacement_A=float(np.linalg.norm(a.coord-b.coord)),in_pocket=i in POCKET))
        # protein-only SASA comparison at pocket residues
        for i in pocket_no170:
            a=sasa[mob].get((chain_id,i)); b=sasa[ref].get((chain_id,i))
            if a is not None and b is not None:
                sasa_rows.append(dict(mobile=mob,reference=ref,chain=chain_id,residue=i,mobile_SASA_A2=a,reference_SASA_A2=b,delta_A2=a-b))

    # Dimer metrics: fit all dimer CA atoms, and fit chain A only then measure chain B.
    mobile3=copy.deepcopy(models[mob]); reference3=copy.deepcopy(models[ref])
    dimer_rms,ndimer=align_dimer(mobile3,reference3)
    mobile4=copy.deepcopy(models[mob]); reference4=copy.deepcopy(models[ref])
    # Fit chain A, then propagate that rigid transform to the complete dimer.
    ma=[]; ra=[]
    for i in sorted(set(std_res(mobile4['A']))&set(std_res(reference4['A']))):
        a=get_atom(std_res(mobile4['A'])[i],'CA'); b=get_atom(std_res(reference4['A'])[i],'CA')
        if a is not None and b is not None: ma.append(a); ra.append(b)
    sup=Superimposer(); sup.set_atoms(ra,ma); sup.apply(mobile4.get_atoms())
    b_rmsd,nb,_=paired_rmsd(mobile4['B'],reference4['B'],None,ca=True)
    dimer_rows.append(dict(mobile=mob,reference=ref,dimer_CA_rmsd_A=dimer_rms,n_dimer_CA=ndimer,
                           chainB_CA_rmsd_after_chainA_fit_A=b_rmsd,n_chainB_CA=nb))

df=pd.DataFrame(rows); df.to_csv(f'{OUT}/conformation_comparisons.tsv',sep='\t',index=False)
dimer_df=pd.DataFrame(dimer_rows); dimer_df.to_csv(f'{OUT}/dimer_conformation_comparisons.tsv',sep='\t',index=False)
pr=pd.DataFrame(perres); pr.to_csv(f'{OUT}/conformation_CA_displacements.tsv',sep='\t',index=False)
sa=pd.DataFrame(sasa_rows); sa.to_csv(f'{OUT}/pocket_protein_only_SASA.tsv',sep='\t',index=False)
print('\nStructural comparisons')
print(df.to_string(index=False))
print('\nPocket SASA summaries (protein-only, residue 170 excluded)')
print(sa.groupby(['mobile','reference']).agg(n=('delta_A2','size'),mean_delta_A2=('delta_A2','mean'),mean_abs_delta_A2=('delta_A2',lambda x:np.mean(np.abs(x))),sum_delta_A2=('delta_A2','sum')).reset_index().to_string(index=False))
print('\nDimer comparisons')
print(dimer_df.to_string(index=False))
print('\nLargest CA displacements by comparison (chain A)')
for (m,r),x in pr[pr.chain=='A'].groupby(['mobile','reference']):
    print(m,r); print(x.sort_values('CA_displacement_A',ascending=False).head(8).to_string(index=False))
