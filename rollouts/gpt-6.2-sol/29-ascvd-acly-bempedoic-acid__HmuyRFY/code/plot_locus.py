import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
p=Path('analysis/tables')
fig,axs=plt.subplots(4,1,figsize=(9,7),sharex=True,layout='constrained')
ids={41909233:('rs2304496','tab:green'),41870918:('rs2353029','tab:purple'),41925424:('rs9905315','tab:orange')};lim=(41.65,42.12)
for ax,n,s in zip(axs,['FIN_LDL','I9_CORATHER','I9_CHD','QTD000266_ACLY'],['FinnGen: LDL cholesterol','FinnGen: Coronary atherosclerosis','FinnGen: Major CHD event','GTEx: Liver ACLY cis-eQTL']):
 if n.startswith('QTD'):
  z=pd.read_csv(p/(n+'.tsv'),sep='\t',names='gene chrom pos ref alt variant n maf pval beta se typ ac an r2 obj gene2 tpm rsid'.split())
 else:
  z=pd.read_csv(p/(n+'.tsv'),sep='\t');z['maf']=np.minimum(z.af_alt,1-z.af_alt)
 z=z[z.maf.ge(.01)&z.pos.between(lim[0]*1e6,lim[1]*1e6)];ax.axvspan(41.866916,41.930551,color='#e7eef5');ax.scatter(z.pos/1e6,-np.log10(z.pval),c='#4b5563',s=9,alpha=.55,linewidths=0)
 for ps,(rs,c) in ids.items():
  w=z[z.pos==ps];ax.scatter(w.pos/1e6,-np.log10(w.pval),color=c,s=28,edgecolor='white',lw=.4,zorder=3,label=rs)
 ax.set_title(s,loc='left',fontsize=10);ax.set_ylabel('−log₁₀(P)');ax.set_ylim(bottom=0);ax.spines[['top','right']].set_visible(False)
axs[0].legend(frameon=False,loc='upper right',ncol=3,fontsize=8);axs[-1].set(xlim=lim,xlabel='Chromosome 17 position (Mb, GRCh38); shaded region is ACLY');plt.savefig('analysis/figures/acly_locus.svg');print('Wrote locus plot')
