from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
O=Path('/app/analysis/tables');F=Path('/app/analysis/figures');F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
# Dependency convergence figure.
chronos=pd.read_csv(O/'depmap24q4_luad_cohort.csv',index_col=0)
guides=pd.read_csv(O/'avana_egfr_model_summary.csv',index_col=0)
rnai=pd.read_csv(O/'demeter2_luad_cohort.csv',index_col=0)
panels=[('CRISPR Chronos',chronos,'EGFR_effect'),('Avana EGFR guide LFC',guides,'median_EGFR_guide_LFC'),('DEMETER2 RNAi',rnai,'EGFR_RNAi_effect')]
groups=['ex19del','L858R','no_detected_EGFR_variant'];labels=['Ex19 del','L858R','WT-like'];colors=['#d1495b','#edae49','#00798c']
fig,axes=plt.subplots(1,3,figsize=(12,4.2),sharey=False)
rng=np.random.default_rng(7)
for ax,(title,d,col) in zip(axes,panels):
 for i,(g,label,color) in enumerate(zip(groups,labels,colors)):
  vals=d.loc[d.group==g,col].dropna().to_numpy()
  if not len(vals):continue
  x=i+rng.uniform(-.12,.12,len(vals));ax.scatter(x,vals,s=26,alpha=.8,color=color,edgecolor='white',linewidth=.4)
  ax.hlines(np.median(vals),i-.23,i+.23,color='black',linewidth=2)
  ax.text(i,ax.get_ylim()[1] if False else np.nan,'')
 ax.axhline(0,color='grey',linewidth=.6,linestyle='--');ax.set_xticks(range(len(groups)),labels);ax.set_title(title);ax.set_ylabel('Dependency score / guide LFC')
 if col=='median_EGFR_guide_LFC':ax.set_yscale('symlog',linthresh=1)
 ax.grid(axis='y',alpha=.2)
fig.suptitle('EGFR dependency in lung adenocarcinoma: CRISPR and RNAi convergence',fontsize=13,y=1.02)
fig.tight_layout();fig.savefig(F/'egfr_dependency_convergence.png',dpi=300,bbox_inches='tight');plt.close(fig)
# PRISM dose-response figure.
long=pd.read_csv(O/'prism_osimertinib_dose_lfc_long.csv');cohort=pd.read_csv(O/'prism_osimertinib_luad_cohort.csv',index_col=0)
z=long[long.screen_id=='MTS010'].merge(cohort[['group','classic_mut','primary_WT','CellLineName']],left_on='ModelID',right_index=True)
fig,ax=plt.subplots(figsize=(7.2,4.8))
for g,label,color in zip(groups,labels,colors):
 q=z[z.group==g].groupby('dose_uM').LFC.agg(['median',lambda x:x.quantile(.25),lambda x:x.quantile(.75)]).reset_index();q.columns=['dose','median','q1','q3']
 ax.plot(q.dose,q['median'],marker='o',label=f'{label} (n={q.shape[0]} doses; {cohort[cohort.group==g].shape[0]} lines)',color=color,linewidth=2)
 ax.fill_between(q.dose,q.q1,q.q3,color=color,alpha=.12)
for mid,row in cohort[cohort.classic_mut].iterrows():
 q=z[z.ModelID==mid].sort_values('dose_uM');ax.plot(q.dose_uM,q.LFC,color='#333333',alpha=.35,linewidth=.8)
ax.set_xscale('log');ax.set_xlabel('Osimertinib dose (µM)');ax.set_ylabel('PRISM log2 fold change vs DMSO');ax.axhline(0,color='grey',linestyle='--',linewidth=.7);ax.legend(frameon=False);ax.grid(alpha=.2)
ax.set_title('Osimertinib dose–response in LUAD cell lines (MTS010)')
fig.tight_layout();fig.savefig(F/'prism_osimertinib_dose_response.png',dpi=300,bbox_inches='tight');plt.close(fig)
print('wrote figures',list(F.glob('*.png')))
