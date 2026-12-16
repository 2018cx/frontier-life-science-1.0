"""Parse RCSB mmCIF coordinates and quantify mavacamten contacts.

The script uses coordinates only (plus chemical-component records), not the
entry titles or publication text.  It reports distances from each XB2 ligand
copy to protein atoms and to nucleotide/phosphate analogues.
"""
from Bio.PDB import MMCIFParser
import numpy as np, pandas as pd, json, os, math
from collections import defaultdict

DATA='/app/data/pdb'
OUT='/app/data'
ids=['9GZ2','9GZ1','9YP9','9YR7','8QYR','8QYQ']
protein_resnames=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL','M3L','MSE'])

def atoms(res):
    return [a for a in res if a.element != 'H']

def coords(res):
    return np.array([a.coord for a in atoms(res)],dtype=float)

def min_dist(r1,r2):
    c1=coords(r1); c2=coords(r2)
    if len(c1)==0 or len(c2)==0: return np.nan
    d=np.sqrt(((c1[:,None,:]-c2[None,:,:])**2).sum(axis=2))
    return float(d.min())

def residue_label(res):
    return f"{res.resname}:{res.id[1]}{res.id[2].strip()}"

rows=[]; contact_rows=[]; ligand_rows=[]
for sid in ids:
    parser=MMCIFParser(QUIET=True)
    st=parser.get_structure(sid,f'{DATA}/{sid}.cif')
    model=next(iter(st))
    # all residues
    allres=[]
    for ch in model:
        for res in ch:
            allres.append((ch,res))
    proteins=[(ch,res) for ch,res in allres if res.resname in protein_resnames and res.id[0]==' ']
    ligands=[(ch,res) for ch,res in allres if res.resname=='XB2']
    nucleotides=[(ch,res) for ch,res in allres if res.resname in ('ADP','ATP','ANP','ACP','PO4','BEF','VO4','MG')]
    for li,(lch,lres) in enumerate(ligands):
        # nearest protein chain by minimum distance
        chain_best=[]
        for ch in model:
            pr=[r for c,r in proteins if c is ch]
            if not pr: continue
            d=min(min_dist(lres,r) for r in pr)
            chain_best.append((d,ch.id,len(pr)))
        chain_best.sort()
        best=chain_best[0] if chain_best else (np.nan,None,0)
        # contacts within 4.0 and 5.0 A, all protein residues
        near=[]
        for ch,r in proteins:
            d=min_dist(lres,r)
            if np.isfinite(d) and d<=5.0:
                near.append((d,ch.id,residue_label(r),r.resname,r.id[1]))
        near.sort()
        for d,chid,lab,rn,pos in near:
            contact_rows.append({'entry':sid,'ligand_copy':li,'ligand_chain':lch.id,'ligand_resseq':lres.id[1],
                                 'protein_chain':chid,'protein_residue':lab,'protein_resname':rn,'protein_resseq':pos,'min_distance_A':d})
        # ligand to nucleotide/phosphate analogues
        lnear=[]
        for ch,r in nucleotides:
            d=min_dist(lres,r)
            if np.isfinite(d): lnear.append((d,ch.id,r.resname,r.id[1]))
        lnear.sort()
        for d,chid,rn,pos in lnear:
            ligand_rows.append({'entry':sid,'ligand_copy':li,'ligand_chain':lch.id,'other_chain':chid,'other_resname':rn,'other_resseq':pos,'min_distance_A':d})
        rows.append({'entry':sid,'ligand_copy':li,'ligand_chain':lch.id,'ligand_resseq':lres.id[1],
                     'nearest_protein_chain':best[1],'nearest_protein_chain_min_A':best[0],
                     'n_protein_residues_within_4A':sum(1 for x in near if x[0]<=4.0),
                     'n_protein_residues_within_5A':len(near),
                     'n_nucleotide_like_within_5A':sum(1 for x in lnear if x[0]<=5.0),
                     'nearest_nucleotide_like':('NA' if not lnear else f'{lnear[0][2]}:{lnear[0][3]} ({lnear[0][0]:.2f} A)')})
pd.DataFrame(rows).to_csv(OUT+'/structure_ligand_summary.tsv',sep='\t',index=False)
pd.DataFrame(contact_rows).to_csv(OUT+'/structure_ligand_protein_contacts.tsv',sep='\t',index=False)
pd.DataFrame(ligand_rows).to_csv(OUT+'/structure_ligand_nucleotide_contacts.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
print('\nContacts <=4A')
c=pd.DataFrame(contact_rows)
print(c[c.min_distance_A<=4].to_string(index=False))
print('\nNucleotide contacts')
print(pd.DataFrame(ligand_rows).to_string(index=False))
