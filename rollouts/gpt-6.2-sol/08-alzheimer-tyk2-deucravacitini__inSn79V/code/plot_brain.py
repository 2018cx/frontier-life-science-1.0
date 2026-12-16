import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
x=pd.read_csv('analysis/tables/brain_models.tsv',sep='\t')
rows={'Immune:HIP':'Microglia/PVM · HIP','Immune:MEC':'Microglia/PVM · MEC','Immune:MTG':'Microglia/PVM · MTG','Astrocyte:HIP':'Astrocytes · HIP','Astrocyte:MTG':'Astrocytes · MTG','Sub-CA1:HIP':'CA1 neurons · HIP'}
colors=['#126486']*3+['#4B792E']*2+['#78508F']
fig,ax=plt.subplots(1,3,figsize=(10.7,3.8),sharey=True,layout='constrained')
for a,(y,title) in zip(ax,[('ISG_I','Type I IFN score'),('ISG_minus_IFNG','Type I IFN minus IFN-γ score'),('TYK2','TYK2 RNA')]):
 q=x[(x.model=='within_AD') & (x.outcome==y)].set_index('stratum').loc[list(rows)]
 for i,((_,r),color) in enumerate(zip(q.iterrows(),colors)):
  a.errorbar(r.beta,i,xerr=[[r.beta-r.low],[r.high-r.beta]],fmt='o',color=color,capsize=3)
 a.axvline(0,color='0.55',lw=1,ls='--'); a.set_title(title,fontsize=10); a.grid(axis='y',alpha=.15)
 a.set_xlabel('Difference in score' if y!='TYK2' else 'Difference in log₂(CPM + 1)',fontsize=9)
ax[0].set_yticks(range(len(rows)),list(rows.values()),fontsize=9); ax[0].invert_yaxis()
fig.suptitle('LATE-positive versus LATE-negative donors within intermediate/high AD neuropathology\nAdjusted estimates and 95% confidence intervals',fontsize=11)
fig.savefig('analysis/figures/brain_forest.png',dpi=200)
