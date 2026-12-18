import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams.update({'font.family':'DejaVu Sans','font.size':9})
d=pd.read_excel('analysis/data/kinase_binding_matrix.xlsx');c='Imatinib (PDB 1IEP)'
a=d.loc[d[c].notna(),['Entrez_Gene_Symbol','Kinase',c]].rename(columns={c:'Kd_nM'})
print('N_MEASURED',len(a),'N_SYMBOLS',a.Entrez_Gene_Symbol.nunique(),'N_NULL_ENTIRE_PANEL',d[c].isna().sum(),'PANEL_ROWS',len(d))
for th in [10,50,100,300,1000,10000]:
 print('S_SELECTIVITY',th,(a.Kd_nM<th).mean(),'N_HITS',(a.Kd_nM<th).sum())
print('ABL_WT',a[a.Kinase.isin(['ABL1-nonphosphorylated','ABL1-phosphorylated'])].to_dict('records'))
print('ALL_HITS_BELOW_WT_PHOSPHO',a[a.Kd_nM<=21].to_string(index=False))
print('FUSION_ASSAY_ROWS',a[a.Kinase.str.contains('BCR')].to_dict('records'))
print('MISSING_NEXT_HITS_IS_NOT_NONBINDING')
print(d.columns[:20].tolist())
a.to_csv('analysis/data/imatinib_affinity_records.csv',index=False)
colors=['#d6604d' if x.startswith('ABL1-') else '#4393c3' if x.startswith(('DDR','KIT','PDGFR','CSF1R')) else '#969696' for x in a.Kinase]
fig,ax=plt.subplots(figsize=(8,5))
a=a.sort_values('Kd_nM');a['rank']=np.arange(1,len(a)+1)
ax.scatter(a['rank'],a.Kd_nM,c=colors,s=44,edgecolor='white',linewidth=.3)
for i,row in a.iterrows():
 if row.Kinase in ['ABL1-nonphosphorylated','ABL1-phosphorylated','DDR1','ABL2','CSF1R','KIT','PDGFRA','PDGFRB','LCK','LYN','FYN','SRC']:
  ax.annotate(f"{row.Kinase}: {row.Kd_nM:g}",(row['rank'],row.Kd_nM),xytext=(4,4),textcoords='offset points',fontsize=8)
ax.set(xscale='log',yscale='log',xlabel='Kinase construct rank (imatinib affinity)',ylabel='Measured Kd (nM)',title='Imatinib has an ABL-centric but not exclusive biochemical profile')
ax.axhline(100,color='#666',ls='--',lw=.8);ax.text(a['rank'].max()*.63,115,'100 nM',color='#666',fontsize=8)
ax.grid(axis='y',alpha=.15)
fig.tight_layout();fig.savefig('analysis/figures/imatinib_affinity.png',dpi=160)
print('FIGURE', 'analysis/figures/imatinib_affinity.png')
