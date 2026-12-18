import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
Path('proof/figures').mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,3,figsize=(12,3.7))
m=pd.read_csv('analysis/results/GSE32537_sample_statistics.csv')
rng=np.random.default_rng(19785)
for i,group in enumerate(['control','IPF']):
 q=m[m.diagnosis==group].TNIK.to_numpy()
 ax[0].scatter(i+rng.uniform(-.14,.14,len(q)),q,alpha=.6,s=11,color=['#547eb5','#d0655e'][i])
 ax[0].scatter([i],[q.mean()],facecolor='black',s=60,marker='_')
ax[0].set_xticks([0,1],['Control n=50','IPF/UIP n=119']);ax[0].set_ylabel('TNIK log2 intensity (probe 8092095)');ax[0].set_title('Bulk tissue: no IPF increase')
ips=m[m.diagnosis=='IPF']
cols=['fvc_pre-bronchodilator_%_predicted',"st._george's_total_score"];labels=['FVC % predicted','St George score (higher=worse)']
for col,label,a in zip(cols,labels,ax[1:]):
 q=ips[[col,'TNIK']].dropna()
 a.scatter(q[col],q.TNIK,color='#76889d',s=12,alpha=.6)
 a.set_xlabel(label);a.set_ylabel('TNIK array intensity');a.set_title(f'IPF severity n={len(q)}, weak null association')
fig.tight_layout();fig.savefig('proof/figures/bulk_TNIK_severity.png',dpi=190)
fig,ax=plt.subplots(1,2,figsize=(8.2,3.8))
w=pd.read_csv('analysis/results/IPF_paired_cell_state.csv')
q=w[['donor','TNIK_myofibroblast_det','TNIK_referencefibroblast_det']].dropna()
for idx,r in q.iterrows():
 ax[0].plot([0,1],[r.TNIK_referencefibroblast_det*100,r.TNIK_myofibroblast_det*100],'-o',color='#4f88b1',alpha=.8,lw=1)
ax[0].set_xticks([0,1],['Other fibroblast-like','Myofibroblast']);ax[0].set_ylim(bottom=0)
ax[0].set_ylabel('Percent cells with TNIK count >0');ax[0].set_title(f'Paired IPF donors n={len(q)}; exact sign-flip p=0.03125')
v=m.Diagnosis if 'Diagnosis' in m else m.diagnosis
ct=m.groupby(['diagnosis']).fibroblast_marker_rank_score.mean()
ax[1].bar(['Control','IPF'],[ct['control'],ct['IPF']],color=['#9bb2c8','#cd8371'])
ax[1].set_ylabel('Fibroblast-marker score (rank SD)');ax[1].set_title('Tissue legitimately changes fibroblast program\n(TNIK:-marker spearman ρ=-0.008 in IPF)')
fig.tight_layout();fig.savefig('proof/figures/cell_state_and_controls.png',dpi=190)
fig,ax=plt.subplots(figsize=(5.2,4.0))
r=pd.read_csv('analysis/results/8ZML_maps_ligand_water.csv')
cm=r.groupby(['component','chain'])['twoFoFc'].mean().unstack()
cm.loc[['A1D8H','HOH']].plot.bar(ax=ax,color=['#bb775f','#4e92ad'])
ax.set_ylabel('Deposited 2Fo-Fc weighted map (local σ)')
ax.set_xticklabels(['Rentosertib (36 atoms)','Water oxygen'],rotation=0)
ax.set_title('PDB 8ZML ligand density readout\n(deposited model-dependent coefficients)')
ax.legend(title='Chain',frameon=False)
fig.tight_layout();fig.savefig('proof/figures/pdb8zml_maps.png',dpi=180)
print('figures written')
