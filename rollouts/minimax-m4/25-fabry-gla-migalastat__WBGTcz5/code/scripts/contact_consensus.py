#!/usr/bin/env python3
import pandas as pd, numpy as np
OUT='/app/analysis/results'
r=pd.read_csv(f'{OUT}/migalastat_residue_contacts.tsv',sep='\t')
# One value per ligand copy/residue, then consensus over four independent active sites.
r=r[r.protein_chain==r.ligand_chain]
g=r.groupby(['protein_resid','protein_resname']).agg(n_sites=('min_distance_A','size'),min_distance_A=('min_distance_A','min'),mean_distance_A=('min_distance_A','mean'),max_distance_A=('min_distance_A','max')).reset_index()
g=g.sort_values('protein_resid'); g.to_csv(f'{OUT}/migalastat_contact_consensus.tsv',sep='\t',index=False)
print(g.to_string(index=False))
c=pd.read_csv(f'{OUT}/migalastat_atom_contacts.tsv',sep='\t')
c=c[(c.protein_chain==c.ligand_chain)&c.polar_3p5]
# Canonical interaction labels; report observed range across sites.
labels={('O4','ASP',92):'O4-Asp92',('O6','ASP',93):'O6-Asp93',('O3','LYS',168):'O3-Lys168',('O4','LYS',168):'O4-Lys168',
        ('N5','ASP',170):'N5-Asp170',('O2','GLU',203):'O2-Glu203',('O3','ARG',227):'O3-Arg227',('O2','ARG',227):'O2-Arg227',('O2','ASP',231):'O2-Asp231'}
rows=[]
for (la,pr,pos),label in labels.items():
 x=c[(c.ligand_atom==la)&(c.protein_resname==pr)&(c.protein_resid==pos)]
 # choose nearest protein atom per ligand copy
 if len(x)==0: continue
 per=x.groupby(['entry','ligand_chain','ligand_resid']).distance_A.min()
 rows.append(dict(interaction=label,n_sites=len(per),min_A=per.min(),mean_A=per.mean(),max_A=per.max(),sites=';'.join(f'{a}:{b}:{d}' for (a,b,d),v in per.items())))
o=pd.DataFrame(rows); o.to_csv(f'{OUT}/migalastat_polar_interaction_consensus.tsv',sep='\t',index=False)
print('\n'+o.to_string(index=False))
