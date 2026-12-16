from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
T=Path('analysis/tables'); O=Path('analysis/figures')
c=pd.read_csv(T/'culture_gene_deseq.tsv',sep='\t'); c=c[(c.gene=='PARP1')&(c.comparison=='SARS-CoV-2 vs Mock')].copy()
c['lo']=c.log2FoldChange-1.96*c.lfcSE;c['hi']=c.log2FoldChange+1.96*c.lfcSE
p=pd.read_csv(T/'patient_models.tsv',sep='\t');p=p[p.endpoint=='PARP1'].copy()
fig,axs=plt.subplots(1,2,figsize=(12,4.4),sharex=True,gridspec_kw={'wspace':0.53},layout='constrained')
labels1=['NHBE (S1)','A549 (S2)','A549 (S5)','A549–ACE2 (S6)','Calu-3 (S7)','A549–ACE2 (S16)']
labels2=['Leukocytes: COVID-19','Leukocytes: ICU','Leukocytes: ICU + markers','PBMC: COVID-19','PBMC: severe/ICU']
for ax,frame,x,labels,title in zip(axs,[c,p],['log2FoldChange','coef'],[labels1,labels2],['A  |  Infection vs matched mock','B  |  Clinical case and severity contrasts']):
 y=np.arange(len(frame)); ax.axvline(0,color='#64748b',ls='--',lw=1); ax.set_axisbelow(True)
 ax.errorbar(frame[x],y,xerr=[frame[x]-frame.lo,frame.hi-frame[x]],fmt='o',lw=1.8,capsize=3,color='#176D78')
 ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_title(title,fontsize=11,fontweight='bold',loc='left',pad=13);ax.set_xlabel('PARP1 log₂ RNA difference (95% CI)',fontsize=10);ax.grid(axis='x',alpha=0.22)
 for k in ['top','right','left']:ax.spines[k].set_visible(False)
fig.savefig(O/'parp1_forest.png',dpi=190,bbox_inches='tight'); print('Saved',O/'parp1_forest.png', 'points',len(c)+len(p))
