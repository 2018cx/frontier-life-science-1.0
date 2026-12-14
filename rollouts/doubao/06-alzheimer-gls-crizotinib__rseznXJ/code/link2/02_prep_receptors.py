import numpy as np, pandas as pd

def parse(path):
    atoms=[]
    for ln in open(path):
        if ln.startswith(('ATOM','HETATM')):
            atoms.append(dict(rec=ln[:6].strip(), serial=ln[6:11], name=ln[12:16], alt=ln[16],
                res=ln[17:20].strip(), chain=ln[21], seq=ln[22:26].strip(),
                x=float(ln[30:38]), y=float(ln[38:46]), z=float(ln[46:54]), occ=ln[54:60], el=ln[76:78].strip()))
    return pd.DataFrame(atoms)

def write_pdb(df, path):
    with open(path,'w') as fh:
        for _,r in df.iterrows():
            ln = f"{r['rec']:<6}{int(r['serial']):>5} {r['name']:<4}{r['alt']}{r['res']:>3} {r['chain']}{int(r['seq']):>4}    {r['x']:>8.3f}{r['y']:>8.3f}{r['z']:>8.3f}{r['occ']:>6}          {r['el']:>2}\n"
            fh.write(ln)
        fh.write('END\n')

jobs = [
 ('/app/data/raw/pdb/5HL1.pdb', ['A','B'], '63J', '/app/analysis/link2/receptors/5HL1_AB_prot.pdb'),
 ('/app/data/raw/pdb/3VOZ.pdb', ['A'],    '04A', '/app/analysis/link2/receptors/3VOZ_A_prot.pdb'),
 ('/app/data/raw/pdb/4O7D.pdb', ['A'],    'ONL', '/app/analysis/link2/receptors/4O7D_A_prot.pdb'),
 ('/app/data/raw/pdb/3VOY.pdb', ['A'],    None,  '/app/analysis/link2/receptors/3VOY_A_prot.pdb')]
import os
os.makedirs('/app/analysis/link2/receptors', exist_ok=True)
centers={}
for src, chains, lig, out in jobs:
    df = parse(src)
    prot = df[(df['rec']=='ATOM') & (df['chain'].isin(chains))]
    write_pdb(prot, out)
    if lig:
        l = df[(df['res']==lig) & (df['chain'].isin(chains))]
        c = l[['x','y','z']].mean().round(3).tolist()
        centers[os.path.basename(out)] = c
        print(os.path.basename(out), 'residues', prot['seq'].astype(int).min(), prot['seq'].astype(int).max(),
              'n_atom', len(prot), 'lig', lig, 'center', c, 'lig_atoms', len(l))
pd.DataFrame(centers).T.rename(columns={0:'cx',1:'cy',2:'cz'}).to_csv('/app/analysis/link2/receptors/box_centers.csv')
