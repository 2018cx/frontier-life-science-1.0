#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,json
import matplotlib.pyplot as plt
from matplotlib import rcParams
ROOT=Path('/app');out=ROOT/'analysis/figures';out.mkdir(exist_ok=True)
rcParams.update({'font.size':8,'figure.dpi':150,'axes.spines.top':False,'axes.spines.right':False})
# Erythroid maturation: actual donor trajectories and total PKLR isoforms.
x=pd.read_csv(ROOT/'analysis/tables/GSE53635_PKLR_current_isoform_aggregate.csv')
stages=['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic']
fig,ax=plt.subplots(figsize=(5.4,3.1))
for donor,g in x.groupby('batch'):
 ax.plot(range(5),[g[g.stage==s].fpkm.iloc[0] for s in stages],'-o',label=donor.replace('donor_','donor '),ms=4,lw=1)
ax.set_yscale('log');ax.set_ylabel('PKLR RNA, sum of current isoforms (FPKM)');ax.set_xticks(range(5),['ProE','Early\nbaso','Late\nbaso','Poly','Ortho']);ax.set_xlabel('Sorted human erythroblasts (GSE53635)');ax.legend(frameon=False,fontsize=7);ax.grid(axis='y',which='both',alpha=.15)
fig.tight_layout();fig.savefig(out/'pklr_erythroid_expression.png',dpi=200);plt.close(fig)
# AF distributions per independent GRCh38 ClinVar classification row with gnomAD allele count >0.
var=pd.read_csv(ROOT/'analysis/tables/clinvar_gnomad_PKLR_exact_GRCh38_join.tsv',sep='\t')
groups=['B_LB','P_LP','Uncertain significance','Conflicting classifications of pathogenicity'];labels=['Benign /\nl.benign','Pathogenic /\nl.pathogenic','Uncertain','Conflicting']
fig,ax=plt.subplots(figsize=(5.6,3.4))
rng=np.random.default_rng(83);colors=['#2680a8','#b23a48','#837da5','#ac8237']
med=[]
for i,gname in enumerate(groups):
 y=(var[(var.group==gname)&(var.AC>0)].AF).clip(lower=1e-7)*100
 lab=labels[i]
 xx=rng.normal(i,.058,len(y));ax.scatter(xx,y,s=7,alpha=.46,color=colors[i],edgecolors='none')
 m=y.median();med.append(m);ax.plot([i-.13,i+.13],[m]*2,color='black',linewidth=1)
 print('FIGURE AF medians',gname,len(y),m,y.max())
for i,g in enumerate(groups):
 print('ROWS',g,len(var[var.group==g]))
ax.set_yscale('log');ax.set_ylabel('gnomAD v4 allele frequency, %');ax.set_xticks(range(4),labels);ax.set_title('Phenotype annotations gain support, but are not uniform',fontsize=9);ax.text(.01,.96,'n=345 exact coordinate/REF/ALT joins; 7 R486W homozygotes',transform=ax.transAxes,fontsize=7,va='top');ax.grid(axis='y',alpha=.15)
fig.tight_layout();fig.savefig(out/'variant_allele_frequency.png',dpi=200);plt.close(fig)
# Ligand contact groups and representative apo/FBP changes; no implied catalytic kinetics.
c=pd.read_csv(ROOT/'analysis/tables/9WDO_ligand_contacts.csv')
ax=plt.subplots(figsize=(5.7,3.2))[1]
for chain,color in [('A','#3d835e'),('C','#e0871a')]:
 d=c[(c.ligand_chain=='A')&(c.ligand_number==601)&(c.protein_chain==chain)]
 d=d.sort_values('P30613_position')
 ax.scatter(d.P30613_position,d.minimum_distance_A,label='Contact chain '+chain,color=color,s=15)
for chain,color in [('A','#3d835e'),('C','#e0871a')]:
 d=c[(c.ligand_chain=='A')&(c.ligand_number==601)&(c.protein_chain==chain)]
 d=d.sort_values('P30613_position')
 for _,r in d.iterrows():ax.text(r.P30613_position,r.minimum_distance_A-.06,f'{r.protein_chain}{r.P30613_position}',ha='center',fontsize=5)
ax.set_xlabel('P30613 residue number');ax.set_ylabel('nearest ligand-heavy-atom distance (Å)');ax.set_title('One mitapivat site bridges A and C subunits of PKR (9WDO)',fontsize=9);ax.legend(frameon=False,fontsize=7);ax.set_ylim(4.8,2.7);ax.grid(alpha=.15)
fig=ax.get_figure();fig.tight_layout();fig.savefig(out/'drug_contact_interface.png',dpi=200);plt.close(fig)
# Pair aligned conformational change.
rows=[]
for control in ['9VXP','9WEZ']:
 d=pd.read_csv(ROOT/f'analysis/tables/{control}_vs_9WDO_pocket_displacements.csv')
 d=d.groupby(['position','residue'],as_index=False).displacement_A.mean();d['control']=control
 rows.append(d)
d=pd.concat(rows)
ctrlorder=d[d.control=='9VXP'].sort_values('displacement_A',ascending=False).position.tolist()
fig,ax=plt.subplots(figsize=(5.7,3.1))
for i,p in enumerate(ctrlorder):
 for c,color in [('9VXP','#7c6fb0'),('9WEZ','#e0871a')]:
  r=d[(d.control==c)&(d.position==p)]
  if len(r):ax.plot([i-.18,i+.18],[0,r.displacement_A.iloc[0]],color=color,lw=1)
  for c,color,off in [('9VXP','#7c6fb0',-.18),('9WEZ','#e0871a',.18)]:
   r=d[(d.control==c)&(d.position==p)]
   if len(r):ax.scatter(i+off,r.displacement_A.iloc[0],color=color,s=8)
pos=list(d[d.control=='9VXP'].position.unique())
ctrlorder9=[p for p in ctrlorder if p in pos]
ax.set_xticks(range(len(ctrlorder9)),ctrlorder9);ax.set_xlabel('Drug-pocket residue (P30613)');ax.set_ylabel('mean CA/CB displacement (Å)');ax.set_title('Bound pocket differs from separately deposited controls',fontsize=9);ax.scatter([],[],color='#7c6fb0',s=10,label='9VXP apo, N-terminal construct truncated');ax.scatter([],[],color='#e0871a',s=10,label='9WEZ FBP-bound');ax.legend(frameon=False,fontsize=7,loc='upper right');ax.grid(axis='y',alpha=.15)
fig.tight_layout();fig.savefig(out/'pocket_conformation_change.png',dpi=200);plt.close(fig)
print('figures created')
