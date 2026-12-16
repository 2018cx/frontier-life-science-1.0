import sys
sys.path.insert(0,'/app/analysis/scripts')
import pandas as pd,numpy as np,matplotlib.pyplot as plt
r=pd.read_csv('/app/analysis/results/disease_association_results.csv')
d=pd.read_csv('/app/analysis/results/GSE136587_deseq2_nos.csv')
m=pd.read_csv('/app/analysis/results/nos2_meta_analysis.csv')
t=pd.read_csv('/app/analysis/results/GSE4302_fluticasone_trial.csv')
g=pd.read_csv('/app/analysis/results/glucocorticoid_class_perturbations.csv')
rows=[]
def add(label,beta,se,color_group): rows.append((label,beta,se,color_group))
x=r[(r.dataset=='GSE67472')&(r.gene=='NOS2')&(r.contrast=='asthma vs healthy')].iloc[0];add('GSE67472 asthma vs healthy',x.log2_fc,x.se,'Disease')
x=r[(r.dataset=='GSE4302')&(r.gene=='NOS2')&(r.contrast=='Asthmatic at baseline vs Healthy control')].iloc[0];add('GSE4302 asthma vs healthy',x.log2_fc,x.se,'Disease')
# any asthma GSE63142 from meta labels is not stored; reconstruct from output values in meta script
add('GSE63142 any asthma vs control',1.104455,0.278319,'Disease')
x=m[m.scope.str.startswith('any asthma')].iloc[0];add('Random-effects airway pooled',x['random'],x['random_se'],'Pooled')
for ds,con,label in [('GSE63142','severe asthmatic vs not severe asthmatic','GSE63142 severe vs mild/mod'),('GSE67940','SA vs not SA','GSE67940 severe vs mild/mod'),('GSE76262','severe asthma vs moderate asthma','GSE76262 severe vs moderate')]:
 x=r[(r.dataset==ds)&(r.gene=='NOS2')&(r.contrast==con)].iloc[0];add(label,x.log2_fc,x.se,'Severity')
x=d[(d.gene=='NOS2')&(d.contrast=='severe vs mild')].iloc[0];add('GSE136587 severe vs mild/mod',x.log2_fc,x.se,'Severity')
x=m[m.scope.str.startswith('severe')].iloc[0];add('Random-effects severity pooled',x['random'],x['random_se'],'Pooled')
x=r[(r.dataset=='GSE69683')&(r.gene=='NOS2')&(r.contrast=='Severe asthma, non-smoking vs Healthy, non-smoking')].iloc[0];add('GSE69683 blood severe vs healthy',x.log2_fc,x.se,'Context')
x=t[t.gene=='NOS2'].iloc[0];add('GSE4302 fluticasone vs placebo',x.ancova_log2_effect,x.ancova_se,'Drug class')
x=g[(g.dataset=='GSE161805')&(g.gene=='NOS2')&(g.contrast=='Budesonide vs control')].iloc[0];add('GSE161805 budesonide vs control',x.log2_fc,x.se,'Drug class')
fig,ax=plt.subplots(figsize=(9,6.5))
y=np.arange(len(rows))[::-1]
colors={'Disease':'#1f77b4','Severity':'#ff7f0e','Pooled':'#2ca02c','Context':'#7f7f7f','Drug class':'#9467bd'}
for yi,(label,b,se,grp) in zip(y,rows):
 ax.errorbar(b,yi,xerr=1.96*se,fmt='o',color=colors[grp],capsize=3)
ax.axvline(0,color='black',lw=.8)
ax.set_yticks(y);ax.set_yticklabels([z[0] for z in rows],fontsize=8)
ax.set_xlabel('NOS2 log2 fold difference (95% CI)')
ax.set_title('NOS2 disease association and glucocorticoid-class perturbation')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0],[0],marker='o',color='w',label=k,markerfacecolor=v,markersize=7) for k,v in colors.items()],loc='lower right',fontsize=8)
fig.tight_layout();fig.savefig('/app/analysis/results/nos2_evidence_forest.png',dpi=180)
print(pd.DataFrame(rows,columns=['label','beta','se','group']).to_string(index=False))
