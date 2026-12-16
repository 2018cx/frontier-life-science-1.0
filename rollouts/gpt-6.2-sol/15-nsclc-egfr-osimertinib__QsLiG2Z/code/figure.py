from pathlib import Path
import pandas as pd,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('analysis/tables'); out=Path('analysis/figures');x=pd.read_csv(p/'prism_luad_doses.tsv',sep='\t');a=pd.read_csv(p/'prism_luad_auc.tsv',sep='\t');x=x[x.name.eq('osimertinib')].merge(a[a.name.eq('osimertinib')][['ModelID','screen_id','logauc']],on=['ModelID','screen_id']);u=pd.read_csv(p/'sanger_raw_screens.tsv',sep='\t');
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False});fig,axs=plt.subplots(1,3,figsize=(12,3.6),layout='constrained');colors={'ex19del':'#00796b','L858R':'#8d438a','WT':'#9c9c9c'}
for ax,(ss,z) in zip(axs[:2],x.groupby('screen_id')):
 for g,k in z.groupby('group'):
  if g not in colors:continue
  for _,j in k.groupby('ModelID'):
   j=j.sort_values('dose');ax.plot(j.dose,j.lfc,color=colors[g],alpha=.18 if g=='WT' else .8,lw=1,marker=None if g=='WT' else '.')
  med=k.groupby('dose').lfc.median(); ax.plot(med.index,med.values,color=colors[g],lw=2,ls='--' if g=='WT' else '-',label={'WT':'WT median','ex19del':'Exon 19 del. median','L858R':'L858R/T790M'}[g]);
 ax.set_xscale('log');ax.axhline(0,color='k',lw=.5);ax.set_title(ss);ax.set_xlabel('Osimertinib (µM)');ax.set_ylim(-9,2);ax.set_ylabel('PRISM log₂ fold change vs vehicle');ax.legend(frameon=False,fontsize=7,loc='lower left')
ax=axs[2];order=u.groupby('line').EGFR_log2fc.median().sort_values().index;ax.axvline(0,color='k',lw=.5)
for i,line in enumerate(order):
 z=u[u.line.eq(line)]; ax.scatter(z.EGFR_log2fc,np.full(len(z),i),color=colors[z.group.iloc[0]],s=26,alpha=.65);ax.plot([z.EGFR_log2fc.median()]*2,[i-.22,i+.22],color=colors[z.group.iloc[0]],lw=2)
ax.set_yticks(range(len(order)),order);ax.invert_yaxis();ax.set_xlabel('EGFR guide median log₂ fold change');ax.set_title('Sanger raw knockout screens');fig.savefig(out/'egfr_perturbations.png',dpi=200)
print(out/'egfr_perturbations.png')
