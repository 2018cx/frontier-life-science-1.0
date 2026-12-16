"""Plot the raw human-atrial force dose response extracted from BioStudies."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D='/app/data'; out='/app/proof/human_atrial_force.png'
my=pd.read_csv(D+'/biostudies_MYH7_human_atrial_force.tsv',sep='\t')
om=pd.read_csv(D+'/biostudies_OME_human_atrial_force.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(6.4,4.2))
for df,label,color,marker in [(my,'mavacamten (MYK-461)','#c0392b','o'),(om,'omecamtiv comparator','#2c7fb8','s')]:
 x=np.log10(df.concentration_M); y=df.mean_force_pct_control; sem=df['sem'] if 'sem' in df.columns else df['sd']/np.sqrt(df['n'])
 ax.errorbar(x,y,yerr=sem,marker=marker,color=color,capsize=3,lw=1.5,label=label)
ax.axhline(100,color='0.5',ls='--',lw=.8); ax.set_xlabel('log10 concentration (M)'); ax.set_ylabel('Force (% of control)'); ax.set_title('Human right-atrial force, raw BioStudies table'); ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig(out,dpi=180); print(out)
