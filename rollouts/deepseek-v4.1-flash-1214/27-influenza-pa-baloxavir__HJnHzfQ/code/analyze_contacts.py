#!/usr/bin/env python3
"""Measure ligand-protein heavy-atom contacts in RCSB coordinate files, per chain/occupancy.
Writes all ligand-protein heavy-atom pairs <=4.5 A and residue-level contact summaries.
"""
import glob, os, json, csv, math
from collections import defaultdict
import numpy as np
from Bio.PDB import PDBParser

PDB_DIR='/app/analysis/data'
OUT='/app/analysis/outputs'
os.makedirs(OUT,exist_ok=True)
parser=PDBParser(QUIET=True)

def dist(a,b):
    return float(np.linalg.norm(a.coord-b.coord))

def contacts_for_res(lig, prot_res, maxd=4.5):
    rows=[]
    for la in lig:
        if la.element=='H': continue
        for res in prot_res:
            for ra in res:
                if ra.element=='H': continue
                d=dist(la,ra)
                if d <= maxd:
                    rows.append((d,res,la,ra))
    return rows

all_pairs=[]; res_summary=[]; ligand_summary=[]
for path in sorted(glob.glob(PDB_DIR+'/*.pdb')):
    pid=os.path.basename(path)[:4]
    s=parser.get_structure(pid,path)[0]
    for chain in s:
        ligand_res=[r for r in chain if r.resname=='E4Z']
        protein_res=[r for r in chain if r.id[0]==' ']
        # metal ions are chain-associated but not protein residues
        for lig in ligand_res:
            lig_atoms=[a for a in lig if a.element!='H']
            # pair contacts
            found=contacts_for_res(lig,protein_res)
            # summarize each protein residue by closest distance and atom pair
            byres=defaultdict(list)
            for d,res,la,ra in found:
                byres[res].append((d,la,ra))
            for res, vals in byres.items():
                vals.sort(key=lambda z:z[0])
                d,la,ra=vals[0]
                res_summary.append({
                    'pdb':pid,'prot_chain':chain.id,'lig_resseq':lig.id[1],
                    'prot_resseq':res.id[1],'prot_resname':res.resname,
                    'min_dist_A':round(d,3),'lig_atom':la.name,'prot_atom':ra.name,
                    'n_atom_pairs_le_4p5':len(vals),
                    'lig_alt':la.altloc,'prot_alt':ra.altloc,
                    'lig_occ':la.occupancy,'prot_occ':ra.occupancy
                })
            all_pairs.extend(res_summary[-len(byres):])
            # contact atom set
            lig_contact_atoms=sorted({la.name for d,res,la,ra in found})
            prot_contact_res=sorted(byres,key=lambda r:min(z[0] for z in byres[r]))
            ligand_summary.append({
                'pdb':pid,'chain':chain.id,'lig_resseq':lig.id[1],
                'lig_heavy_atoms':len(lig_atoms),'n_contact_atoms_le_4p5':len(lig_contact_atoms),
                'contact_atoms':';'.join(lig_contact_atoms),
                'n_contact_residues_le_4p5':len(prot_contact_res),
                'contact_residues':';'.join(f'{r.resname}{r.id[1]}' for r in prot_contact_res),
                'n_contact_atom_pairs_le_4p5':len(found)
            })

# write CSV
for name,rows in [('ligand_contacts_all',res_summary),('ligand_summary_all',ligand_summary)]:
    if rows:
        keys=list(rows[0].keys())
        with open(f'{OUT}/{name}.csv','w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)
print('PDB ligand instances',len(ligand_summary),'residue-contact rows',len(res_summary))
print('complexes',sorted(set(r['pdb'] for r in ligand_summary)))

# Consensus/median residue list across independent chains/entries, show those present in >=70% of complex ligand instances or residue-level nearest median
from statistics import median
bykey=defaultdict(list)
for r in res_summary: bykey[(r['pdb'],r['prot_resseq'],r['prot_resname'])].append(r['min_dist_A'])
for key,ds in sorted(bykey.items()):
    print('DETAIL',key,'n_chains',len(ds),'median_min_A',round(median(ds),2),'min_A',round(min(ds),2),'range',round(min(ds),2),round(max(ds),2))
