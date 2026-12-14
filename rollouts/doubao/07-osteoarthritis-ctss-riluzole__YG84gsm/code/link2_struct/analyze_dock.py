import os, re, glob, json
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
BASE='/app/analysis/link2_struct'
GROUPS={'657':'riluzole','GNF':'positive_control','O64':'positive_control','Q1H':'positive_control',
        'AIN':'negative_control','IBP':'negative_control','CFF':'negative_control','NPX':'negative_control'}
NATIVE={'2F1G':'GNF_A_native.pdb','6YYP':'Q1H_native_raw.pdb','3OVX':'O64_A_native.pdb'}
CYS_PDB={'2F1G':'2F1G_A_prep.pdb','6YYP':'6YYP_A_prep.pdb','3OVX':'3OVX_A_prep.pdb'}
CATALYTIC_SG={'2F1G':('CYS','25'),'3OVX':('CYS','25'),'6YYP':('CSO','27')}

def parse_aff(logpath):
    aff=[]
    for line in open(logpath):
        m=re.match(r'\s*(\d+)\s+(-?\d+\.\d+)\s+', line)
        if m: aff.append(float(m.group(2)))
    return aff

def pdbqt_coords(path, first_model_only=True):
    models=[]; cur=[]
    for line in open(path):
        if line.startswith('MODEL'): cur=[]
        elif line.startswith('ENDMDL'): models.append(cur); cur=[]
        elif line.startswith(('ATOM','HETATM')):
            xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
            cur.append((line[12:16].strip(),xyz))
    if cur and not models: models=[cur]
    return models[0] if first_model_only else models

def pdb_lig_coords(path):
    out=[]
    for line in open(path):
        if line.startswith(('ATOM','HETATM')):
            out.append((line[12:16].strip(),np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])))
    return out

def cys_sg(receptor_prep, spec):
    resn, resnum = spec
    for line in open(os.path.join(BASE,receptor_prep)):
        if line.startswith(('ATOM','HETATM')) and line[12:16].strip()=='SG' and line[17:20].strip()==resn and line[22:26].strip()==resnum:
            return np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
    return None

rows=[]
for log in sorted(glob.glob(f'{BASE}/scores/*.log')):
    name=os.path.basename(log).replace('.log','')
    aff=parse_aff(log)
    if not aff: continue
    rec, lig = name.split('_',1)
    rows.append({'job':name,'receptor':rec,'ligand_job':lig,'ligand':lig.split('_')[0],
                 'best_affinity':aff[0],'n_poses':len(aff),'all_aff':';'.join(map(str,aff))})
scores=pd.DataFrame(rows)
scores['group']=scores['ligand'].map(GROUPS).fillna('riluzole_variant' if False else 'other')
scores.to_csv(f'{BASE}/all_scores.csv', index=False)
# main comparison (single-seed jobs)
main=scores[~scores['ligand_job'].str.contains('seed|7bnj')]
piv=main.pivot_table(index='ligand', columns='receptor', values='best_affinity')
piv['mean']=piv.mean(axis=1); piv['sd']=piv.std(axis=1); piv['group']=[GROUPS.get(i,'?') for i in piv.index]
piv.to_csv(f'{BASE}/score_pivot.csv')
# group summary
gs=main.groupby('group')['best_affinity'].agg(['mean','std','min','max','count'])
gs.to_csv(f'{BASE}/group_summary.csv')
# riluzole multi-seed stability
seed=scores[scores['ligand_job'].str.contains('seed')]
seed.groupby('receptor')['best_affinity'].agg(['mean','std','min','max']).to_csv(f'{BASE}/riluzole_seed_stability.csv')
# 7bnj conformer
conf=scores[scores['ligand_job'].str.contains('7bnj')][['receptor','best_affinity']]
conf.to_csv(f'{BASE}/riluzole_7bnj_conformer.csv', index=False)
# geometry of best riluzole pose
geo=[]
for rec in ['2F1G','6YYP','3OVX']:
    lig=pdbqt_coords(f'{BASE}/dock_results/{rec}_657.pdbqt')
    lxyz=np.array([p for _,p in lig])
    sg=cys_sg(CYS_PDB[rec], CATALYTIC_SG[rec])
    native=np.array([p for _,p in pdb_lig_coords(os.path.join(BASE,NATIVE[rec]))])
    d_sg=np.linalg.norm(lxyz-sg,axis=1).min()
    d_native=np.linalg.norm(lxyz.mean(0)-native.mean(0))
    # contacts within 4.5 A of receptor (use prep pdb heavy atoms)
    rec_coords=[]
    for line in open(os.path.join(BASE,CYS_PDB[rec])):
        if line.startswith('ATOM') and not line[12:16].strip().startswith('H'):
            rec_coords.append((line[17:20].strip(), line[22:26].strip(), np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])))
    contacts={}
    for resn,resnum,rc in rec_coords:
        if np.linalg.norm(lxyz-rc,axis=1).min()<=4.0:
            contacts[f'{resn}{resnum}']=contacts.get(f'{resn}{resnum}',0)+1
    geo.append({'receptor':rec,'nearest_atom_to_Cys25SG_A':round(float(d_sg),2),
                'centroid_dist_to_native_ligand_A':round(float(d_native),2),
                'n_contact_residues_4A':len(contacts),'contacts':','.join(sorted(contacts))})
pd.DataFrame(geo).to_csv(f'{BASE}/riluzole_pose_geometry.csv', index=False)
print(piv.round(2)); print(); print(gs.round(2)); print(); print(seed.groupby('receptor')['best_affinity'].agg(['mean','std','min','max']).round(2)); print(); print(pd.DataFrame(geo).to_string())
