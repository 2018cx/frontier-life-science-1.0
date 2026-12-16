#!/usr/bin/env python3
import re, pandas as pd, numpy as np, matplotlib.pyplot as plt
OUT='/app/analysis/results'
cv=pd.read_csv(f'{OUT}/clinvar_gla_classified.tsv',sep='\t')
x=cv[cv.is_mane_small & cv.is_PLP & cv.criteria_provided]
pos=[]
for e in x.p_expr.dropna(): pos += [int(z) for aa,z in re.findall(r'([A-Z][a-z]{2})(\d+)',e) if aa!='Ter']
pos=np.array(pos)
gn=pd.read_csv(f'{OUT}/gnomad_gla_missense_positions.tsv',sep='\t')
st=pd.read_csv(f'{OUT}/gla_3S5Y_chainA_residue_features.tsv',sep='\t')
fig,ax=plt.subplots(3,1,figsize=(13,9),sharex=True)
bins=np.arange(1,431,20)
ax[0].hist(pos,bins=bins,color='#b2182b',alpha=.85,label='ClinVar P/LP variant records')
ax[0].hist(gn.position,bins=bins,color='#2166ac',alpha=.45,label='gnomAD missense variant records')
ax[0].axvspan(1,31,color='gray',alpha=.15,label='signal peptide')
ax[0].set_ylabel('variant records / bin'); ax[0].legend(loc='upper right',fontsize=8); ax[0].set_title('GLA variant distribution and structural context')
ax[1].scatter(st.position,st.relative_SASA,s=10,c=st.min_distance_to_DGJ_A,cmap='viridis',vmin=0,vmax=30)
ax[1].axhline(.2,color='black',ls='--',lw=.8); ax[1].set_ylabel('relative SASA (3S5Y chain A)'); ax[1].set_ylim(0,1.25)
sc=ax[1].collections[0]; cb=fig.colorbar(sc,ax=ax[1],pad=.01); cb.set_label('min distance to DGJ (A)')
plp=set(pos); ax[1].scatter([p for p in st.position if p in plp],st[st.position.isin(plp)].relative_SASA,s=22,facecolors='none',edgecolors='#b2182b',linewidths=.7,label='P/LP position')
ax[1].legend(loc='upper right',fontsize=8)
ax[2].plot(st.position,st.min_distance_to_DGJ_A,color='black',lw=.8)
ax[2].axhline(4,color='#b2182b',ls='--',lw=.8,label='4 A contact cutoff')
ax[2].axhline(8,color='#ef8a62',ls='--',lw=.8,label='8 A near-pocket cutoff')
ax[2].set_ylabel('min distance to DGJ (A)'); ax[2].set_xlabel('UniProt residue'); ax[2].legend(loc='upper right',fontsize=8)
ax[2].set_xlim(1,430)
plt.tight_layout(); plt.savefig(f'{OUT}/gla_variant_structure_map.png',dpi=180)
print('wrote',f'{OUT}/gla_variant_structure_map.png')
