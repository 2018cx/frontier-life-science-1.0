from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
p=pd.read_csv(A/'local_results.csv'); p=p[p.model.isin(['histology','fixed_local'])]
labels=[('Immune','HIP','Microglia/PVM · hippocampus'),('Immune','MEC','Microglia/PVM · medial entorhinal'),('Immune','MTG','Microglia/PVM · middle temporal'),('Astrocyte','HIP','Astrocytes · hippocampus'),('Astrocyte','MEC','Astrocytes · medial entorhinal'),('Astrocyte','MTG','Astrocytes · middle temporal'),('Sub-CA1','HIP','Subiculum/CA1 · hippocampus'),('CA2-4','HIP','CA2–4 · hippocampus'),('DG','HIP','Dentate gyrus · hippocampus'),('Immune','paired','Microglia/PVM · within donor'),('Astrocyte','paired','Astrocytes · within donor')]
fig,axs=plt.subplots(1,2,figsize=(11,6.35),sharey=True);fig.subplots_adjust(left=.34,right=.97,top=.81,bottom=.18,wspace=.10)
colors=['#156b85','#09735c','#664993','#9c481b'];names=[]
for j,(end,lab) in enumerate([('IFN_I','Type I IFN panel'),('TYK2','TYK2 transcript')]):
 ax=axs[j];ax.set_title(lab,fontsize=12,weight='bold',loc='left',pad=10,color='#182836');ax.set_xlim(-1.35,1.35);ax.set_ylim(-.7,len(labels)-.3);ax.axvline(0,color='#65737b',ls='--',lw=1);ax.grid(axis='x',color='#e5ebee');ax.set_axisbelow(True);ax.set_xticks([-1,-.5,0,.5,1]);ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=7,colors='#233340',labelsize=10)
 for i,(cell,region,name) in enumerate(labels):
  x=p[(p.endpoint==end)&(p.cell==cell)&(p.region==region)].iloc[0];y=len(labels)-1-i
  if j==0:names.append(f'{name}   {int(x.n)}')
  c=colors[0 if i<3 else 1 if i<6 else 2 if i<9 else 3];ax.errorbar(x.beta,y,xerr=[[x.beta-x.lo],[x.hi-x.beta]],fmt='o' if i<9 else 'D',markersize=5,capsize=3,color=c,lw=1.6)
 for y in [7.5,4.5,1.5]:ax.axhline(y,color='#dfe6e9',lw=1)
axs[0].set_yticks(range(len(labels))[::-1],labels=names);fig.text(.032,.93,'Local phospho-TDP-43 and RNA in Alzheimer’s disease',fontsize=17,weight='bold',color='#162a38');fig.text(.032,.88,'SEA-AD  /  Positive minus negative grey matter  /  Dots: adjusted estimates, lines: 95% confidence intervals',fontsize=11,color='#405466');fig.text(.032,.10,'Numbers beside labels are donor counts. Axis: change in log₂(CPM + 0.5), averaged over genes for the IFN panel.',fontsize=10,color='#405466');fig.text(.032,.052,'Regional models adjust for AD grade, age, sex, PMI, RIN, tau and amyloid. Diamonds use donor and region fixed effects.',fontsize=10,color='#405466');fig.savefig(A/'local_effects.png',dpi=180);print('figure',A/'local_effects.png')
