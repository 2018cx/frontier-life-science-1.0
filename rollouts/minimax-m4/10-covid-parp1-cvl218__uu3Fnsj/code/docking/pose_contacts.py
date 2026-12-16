#!/usr/bin/env python3
import math
from pathlib import Path
import pandas as pd
ROOT=Path('/app/analysis/docking')

def atoms(path, model=1):
    out=[];current=0
    for line in open(path):
        if line.startswith('MODEL'):
            current=int(line.split()[1])
        if line.startswith('ENDMDL') and current==model:
            break
        if current not in (0,model):
            continue
        if line.startswith(('ATOM  ','HETATM')):
            try:
                x=float(line[30:38]);y=float(line[38:46]);z=float(line[46:54])
            except ValueError:
                continue
            out.append({'name':line[12:16].strip(),'resname':line[17:20].strip(),
                        'chain':line[21].strip(),'resseq':line[22:26].strip(),
                        'element':line[76:78].strip() or line[12:16].strip()[0],
                        'x':x,'y':y,'z':z})
    return out

def contacts(lig, rec, cutoff=4.0):
    rows=[]
    for a in lig:
        for b in rec:
            d=math.dist((a['x'],a['y'],a['z']),(b['x'],b['y'],b['z']))
            if d<=cutoff:
                rows.append({'ligand_atom':a['name'],'ligand_element':a['element'],
                             'residue':f"{b['chain']}:{b['resname']}{b['resseq']}",
                             'receptor_atom':b['name'],'receptor_element':b['element'],
                             'distance_A':d,
                             'polar_candidate':a['element'] in ('N','O') and b['element'] in ('N','O') and d<=3.5})
    return pd.DataFrame(rows).sort_values('distance_A')

rec=atoms(ROOT/'inputs'/'6NRG_protein.pdb')
allrows=[]
for name in ['KYY_crystal','CVL218_protonated','CVL218_neutral','olaparib','benzamide']:
    lig=atoms(ROOT/'results'/f'{name}_out.pdbqt',1)
    c=contacts(lig,rec)
    c.insert(0,'ligand',name)
    allrows.append(c)
    print('\n',name)
    print(c.groupby('residue').agg(n_contacts=('distance_A','size'),min_distance_A=('distance_A','min'),polar=('polar_candidate','any')).sort_values('min_distance_A').head(20).to_string())
    print('polar candidates')
    print(c[c.polar_candidate].to_string(index=False))
pd.concat(allrows,ignore_index=True).to_csv(ROOT/'results'/'pose_contacts.csv',index=False)
