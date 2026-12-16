#!/usr/bin/env python3
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
ROOT=Path('/app');T=ROOT/'analysis/tables';F=ROOT/'analysis/figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'figure.dpi':160})
# Locus plot
m=pd.read_csv(T/'IL4R_asthma_eQTLGen_harmonized.csv')
fig,ax=plt.subplots(2,1,figsize=(9,5.6),sharex=True)
ax[0].scatter(m.base_pair_location/1e6,-np.log10(m.Pvalue),s=5,c='#4C78A8',alpha=.65)
ax[0].set_ylabel('eQTLGen IL4R\n$-\\log_{10}p$');ax[0].set_ylim(0,200)
ax[1].scatter(m.base_pair_location/1e6,-np.log10(m.p_value),s=5,c='#E45756',alpha=.65)
ax[1].set_ylabel('Asthma GWAS\n$-\\log_{10}p$');ax[1].set_xlabel('chr16 position (Mb, GRCh37)')
for a in ax:
 a.axvspan(27.324989,27.376099,color='grey',alpha=.12)
 a.set_xlim(m.base_pair_location.min()/1e6,m.base_pair_location.max()/1e6)
for rs,color in [('rs1110470','#1B4F72'),('rs7184464','#7D3C98'),('rs1981551','#117A65'),('rs3785356','#922B21'),('rs3024664','#B9770E'),('rs1805010','#5D6D7E')]:
 r=m[m.variant_id==rs]
 if len(r):
  r=r.iloc[0]
  ax[0].scatter(r.base_pair_location/1e6,-np.log10(r.Pvalue),s=28,c=color,edgecolor='black',zorder=5)
  ax[1].scatter(r.base_pair_location/1e6,-np.log10(r.p_value),s=28,c=color,edgecolor='black',zorder=5)
  ax[0].annotate(rs,(r.base_pair_location/1e6,-np.log10(r.Pvalue)),xytext=(3,3),textcoords='offset points',fontsize=7)
  ax[1].annotate(rs,(r.base_pair_location/1e6,-np.log10(r.p_value)),xytext=(3,3),textcoords='offset points',fontsize=7)
fig.suptitle('IL4R locus: strong eQTL and asthma signals, but distinct primary leads',fontsize=11)
fig.tight_layout();fig.savefig(F/'il4r_locus.png',bbox_inches='tight');plt.close(fig)
# Structural footprints
s=json.load(open(T/'structure_summary.json'))
fp=s['footprints_uniprot_4p5A'];shared=set(s['shared_IL4_IL13_primary'])
rows=[('Dupilumab Fab (6WGL)',fp['dupilumab'],'#D62728'),('IL-4 binary (1IAR)',fp['IL4_binary'],'#1F77B4'),
      ('IL-4 ternary (3BPN)',fp['IL4_ternary'],'#17BECF'),('IL-13 ternary (3BPO)',fp['IL13_ternary'],'#2CA02C'),
      ('Engineered IL-13 (5E4E)',fp['IL13_engineered_ternary'],'#98DF8A'),('Different-site Fab (6OEL)',fp['fab_control'],'#7F7F7F')]
fig,ax=plt.subplots(figsize=(9,3.8))
for x in sorted(shared):ax.axvline(x,color='#F5B041',alpha=.22,lw=5,zorder=0)
for i,(label,pos,color) in enumerate(rows):
 y=len(rows)-i
 ax.scatter(pos,[y]*len(pos),s=38,c=color,edgecolor='black',linewidth=.3,zorder=3)
 ax.plot([min(pos),max(pos)],[y,y],c=color,lw=1,alpha=.5)
ax.set_yticks(range(1,len(rows)+1));ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_xlim(26,232);ax.set_xlabel('IL-4Rα residue (UniProt P24394; extracellular domain 26–232)')
ax.set_title('Receptor contacts at ≤4.5 Å; gold bands are residues contacted by both IL-4 and IL-13',fontsize=10)
fig.tight_layout();fig.savefig(F/'il4r_structural_footprints.png',bbox_inches='tight');plt.close(fig)
# Perturbation summary
rev=pd.read_csv(T/'GSE140900_mouse_HDM_signature_reversal.csv')
fig,ax=plt.subplots(figsize=(6.5,3.6))
x=np.arange(len(rev));ax.bar(x,rev.fraction_induced_reversed,color=['#D62728','#4C78A8','#54A24B'])
ax.set_xticks(x);ax.set_xticklabels(['IL-4Rα antibody','IL-4 antibody','IL-13 trap'],rotation=15)
ax.set_ylim(0,1);ax.set_ylabel('Fraction of HDM-induced genes reversed')
for i,v in enumerate(rev.fraction_induced_reversed):ax.text(i,v+.015,f'{v:.1%}',ha='center')
ax.set_title('HDM lung signature reversal versus matched isotype controls')
fig.tight_layout();fig.savefig(F/'hdm_signature_reversal.png',bbox_inches='tight');plt.close(fig)
print('saved',list(F.glob('*.png')))
