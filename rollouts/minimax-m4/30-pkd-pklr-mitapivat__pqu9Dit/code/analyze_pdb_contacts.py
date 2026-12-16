#!/usr/bin/env python3
"""Contact and pocket analysis for mitapivat-bound PKLR structures."""
from Bio.PDB import PDBParser
import json, math, csv, os, itertools
base='/app/data/raw/pdb'; out='/app/analysis/tables'; os.makedirs(out,exist_ok=True)
ids=['9WDQ','9WDR','9WDT','9WDO','8XFD','14CK']
parser=PDBParser(QUIET=True)
allrows=[]
for sid in ids:
    s=parser.get_structure(sid,f'{base}/{sid}.pdb')
    model=next(iter(s))
    for chain in model:
        ligs=[r for r in chain if r.resname.strip()=='WV2']
        for lig in ligs:
            latoms=[a for a in lig if a.element!='H']
            # protein atoms in all chains, excluding water/ligands
            prot=[]
            for c in model:
                for r in c:
                    if r.id[0].strip()!='' or r.resname.strip() in ('HOH','WV2'): continue
                    for a in r:
                        if a.element!='H': prot.append((c.id,r,a))
            contacts=[]
            for chain_id,r,a in prot:
                d=min(math.dist(a.coord,b.coord) for b in latoms)
                if d<=4.0:
                    # closest ligand atom
                    b=min(latoms,key=lambda x:math.dist(a.coord,x.coord))
                    contacts.append((d,chain_id,r.id[1],r.resname.strip(),a.name,b.name))
            contacts.sort()
            # unique residues
            res={ (c,ri,rn) for d,c,ri,rn,an,bn in contacts }
            allrows.append({'entry':sid,'chain':chain.id,'ligand_resseq':lig.id[1],'ligand_atoms':len(latoms),'protein_atoms_within_4A':len(contacts),'residues_within_4A':len(res),'min_distance_A':contacts[0][0] if contacts else None,'residues':';'.join(f'{c}:{rn}{ri}' for c,ri,rn in sorted(res,key=lambda x:(x[0],x[1]))),'contact_details':';'.join(f'{c}:{rn}{ri}.{an}-{bn}:{d:.3f}' for d,c,ri,rn,an,bn in contacts[:40])})
            print(sid,chain.id,'lig',lig.id[1],'atoms',len(latoms),'contacts',len(contacts),'residues',len(res),'min',contacts[0][0] if contacts else None)
            print('  ',allrows[-1]['residues'])
with open(f'{out}/pdb_mitapivat_contacts.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(allrows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(allrows)
json.dump(allrows,open('/app/data/raw/pdb_mitapivat_contacts.json','w'),indent=1)
