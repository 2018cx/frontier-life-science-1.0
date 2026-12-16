#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np, json, math
root='/app/analysis/data/'
cases=[('6JP5','A','C5U','nifedipine-Cav1.1'),('8HMB','D','A1AC8','benidipine-Cav1.2'),('7JPX','A','6UB','amlodipine-Cav1.1'),('6JP8','A','C8U','BayK8644-Cav1.1'),('6JPA','A','9Z9','verapamil-Cav1.1'),('6JPB','A','C9F','diltiazem-Cav1.1')]
parser=MMCIFParser(QUIET=True)
out={}
for sid,pchain,lcomp,label in cases:
    s=parser.get_structure(sid,root+sid+'.cif'); model=s[0]
    pc=model[pchain]
    lig=[res for chain in model for res in chain if res.id[0]!=' ' and res.resname==lcomp]
    if len(lig)!=1:
        print('ligand residues',sid,[(r.resname,r.id) for r in lig]); continue
    lr=lig[0]; latoms=[a for a in lr.get_atoms() if a.element!='H']
    contacts=[]
    for res in pc:
        if res.id[0]!=' ': continue
        atoms=[a for a in res.get_atoms() if a.element!='H']
        if not atoms: continue
        dmin=min(np.linalg.norm(a.coord-b.coord) for a in atoms for b in latoms)
        if dmin<=5.0:
            contacts.append({'chain':pchain,'resseq':res.id[1],'resname':res.resname,'min_distance':float(dmin),'n_atom_pairs_le_4':int(sum(np.linalg.norm(a.coord-b.coord)<=4.0 for a in atoms for b in latoms))})
    contacts=sorted(contacts,key=lambda x:x['min_distance'])
    out[label]={'pdb':sid,'protein_chain':pchain,'ligand_chain':lr.get_parent().id,'ligand_comp':lcomp,'ligand_heavy_atoms':len(latoms),'contacts_le_5A':contacts,'n_contacts_le_4A':sum(c['min_distance']<=4.0 for c in contacts),'n_contacts_le_5A':len(contacts)}
    print('\n',label,sid,'ligand atoms',len(latoms),'residues <=4A',out[label]['n_contacts_le_4A'],'<=5A',len(contacts))
    for c in contacts: print(c)
json.dump(out,open('/app/analysis/results/structure_ligand_contacts.json','w'),indent=1)
