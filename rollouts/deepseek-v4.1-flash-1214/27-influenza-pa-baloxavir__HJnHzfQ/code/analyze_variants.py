#!/usr/bin/env python3
"""Variant burden + observable structural contacts for treatment-emergent/natural PA variants.
Focus variants evidenced by the PDB entries in our structural dataset: I38T, E119D, A36V (+ contact-defining I120 etc).
Uses our full-length UniProt PA sequences and site_entropy table, and measured coordinate distances.
"""
import csv, json, collections, ast, re
SITES=json.load(open('/app/analysis/data/conservation_sites.json'))
# Load row table
D={}
for r in csv.DictReader(open('/app/analysis/outputs/ligand_contacts_all.csv')):
    key=(r['pdb'],int(r['prot_resseq']),r['prot_resname'])
    D.setdefault(key,[]).append(float(r['min_dist_A']))
# Variant panel. coords correspond to full length PA; B uses distinct residue numbering.
variants=[
 ('H1N1','I38T',38,'I','T'),('H1N1','E119D',119,'E','D'),('H1N1','A36V',36,'A','V'),
 ('influenza B','I38T',38,'I','T'),
 ('H1N1','I120?',120,'I',None),('H1N1','E80?',80,'E',None),('H1N1','H41?',41,'H',None),
 ('influenza B','E120?',120,'E',None),('influenza B','E81?',81,'E',None),('influenza B','D109?',109,'D',None),('influenza B','H41?',41,'H',None)
]
print('Natural variant frequencies in UniProt full-length PA set (deduplicated):')
for vir,name,pos,wt,mut in variants[:4]:
    group='A_all' if vir=='H1N1' else 'B'
    s=SITES['positions'][str(pos)][group]
    c=s['counts']; depth=s['depth']
    print(f'{vir} {name} pos={pos} wt={wt} depth={depth} wt_n={c.get(wt,0)} mut_n={c.get(mut,0) if mut else 0} counts={c}')
# per group exact count at mutation positions, plus H1/H3/other
print('\nGroup counts at selected positions:')
for pos in [36,38,41,80,81,108,109,119,120,134,135]:
    print(pos, {g:{'depth':SITES['positions'][str(pos)][g]['depth'],'counts':SITES['positions'][str(pos)][g]['counts']} for g in ['A_H1N1','A_H3N2','A_other','B']})

# Structural distance contrast: for each PDB, closest min distance for reference variant position and all pocket residues.
print('\nStructural comparison at variant sites (min heavy-atom distance to BXA/E4Z; median across chains):')
for pdb,pos in [('6FS6',38),('6FS7',38),('7K0W',38),('7KAF',38),('8T5V',36),('8T5W',38),('7KBC',119),('6FS8',38),('6FS9',38)]:
    vals=[v for (p,r,n),d in D.items() if p==pdb and r==pos for v in d]
    resnames=sorted(set(n for (p,r,n) in D if p==pdb and r==pos))
    if vals:
        print(pdb,'pos',pos,'res',resnames,'n_chains',len(vals),'min',round(min(vals),2),'median',round(sorted(vals)[len(vals)//2],2),'max',round(max(vals),2))
    else:
        # find residues near in PDB via pocket csv
        rows=[r for r in csv.DictReader(open('/app/analysis/outputs/pocket_residue_distances_all.csv')) if r['pdb']==pdb and int(r['prot_resseq'])==pos]
        print(pdb,'pos',pos,'res',[(r['prot_resname'],r['min_dist_A']) for r in rows])
# Compute delta in binding site after local perturbation by comparing pocket composition/contacts in pairs.
print('\nPairwise matched ligand contact summary (median min distance for 15 canonical pocket positions):')
def medvals(pdb):
    out={}
    for (p,r,n),ds in D.items():
        if p==pdb and r in {20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135}:
            out[r]=sorted(ds)[len(ds)//2]
    return out
for a,b in [('6FS6','6FS7'),('7K0W','7KAF'),('6FS8','6FS9'),('7K0W','7KBC'),('8T5V','8T5W')]:
    if a not in [p for (p,r,n) in D] or b not in [p for (p,r,n) in D]: continue
    ma,mb=medvals(a),medvals(b)
    common=sorted(set(ma)&set(mb))
    dif=[mb[k]-ma[k] for k in common]
    print(a,'vs',b,'pocket_common',len(common),'delta_dist mean',round(sum(dif)/len(dif),3),'max_abs',round(max(abs(x) for x in dif),3), 'by_res',{k:round(mb[k]-ma[k],2) for k in common if abs(mb[k]-ma[k])>=0.25})
