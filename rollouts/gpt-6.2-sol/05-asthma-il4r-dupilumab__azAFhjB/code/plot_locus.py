from coloc import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(4,1,figsize=(9,7.4),sharex=True,layout='constrained'); g=fg(ends[0]); g=g[g.af_alt.between(.01,.99)]; w=.25
colors=['#264653','#C55836','#2A8074','#6B55A0'];datas=[g];labs=['FinnGen: main-diagnosis asthma','GTEx: whole-blood IL4R mRNA','GTEx: lung IL4R mRNA','Memory Th2: IL4R mRNA'];
for qn in ['QTD000356','QTD000271','QTD000454']:
 q=qt(qn);q=q[q.gene_id.str.split('.').str[0].eq(G)&q.maf.ge(.01)];datas.append(q)
for ax,data,col,lab in zip(axs,datas,colors,labs):
 d=data[data.pos.between(lo-250000,hi+250000)];ax.axvspan(lo/1e6,hi/1e6,color='#e8ecee',zorder=0);ax.scatter(d.pos/1e6,-np.log10(d.pvalue),s=7,alpha=.5,c=col,edgecolors='none');ax.text(.99,.91,lab,transform=ax.transAxes,ha='right',va='top');ax.set_ylim(0,max(-np.log10(d.pvalue))*1.22)
 for v,style,lc in [(27344903,'--','#7B473A'),(27320573,':','#384B67')]:ax.axvline(v/1e6,ls=style,c=lc,lw=.85,alpha=.85)
axs[0].annotate('rs144651842',xy=(27.344903,25.07),xytext=(-9,5),textcoords='offset points',ha='right',color='#7B473A',fontsize=9);axs[1].annotate('rs6498011',xy=(27.320573,9.6),xytext=(-6,5),textcoords='offset points',ha='right',color='#384B67',fontsize=9)
fig.supxlabel('Chromosome 16 position (GRCh38, Mb)');fig.supylabel('−log₁₀(P)');fig.savefig('/app/proof/il4r_locus.png',dpi=170)
