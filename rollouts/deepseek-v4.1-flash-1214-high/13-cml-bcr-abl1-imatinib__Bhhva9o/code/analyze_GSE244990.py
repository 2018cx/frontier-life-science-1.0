import gzip,re,json,sys
import pandas as pd,numpy as np
from scipy.stats import ttest_ind,false_discovery_control,pearsonr,spearmanr
# metadata
meta=[]
for line in gzip.open('analysis/sources/GSE244990_family.soft.gz','rt'):
 if line.startswith('!Sample_title'):
  t=line.strip().split(' = ',1)[1]
  m=re.match(r'(COHP_\d+)_(\d+)_(.+?)_(\d+)wks$',t)
  if m: meta.append({'sid':m.group(1),'mouse':m.group(2),'group':m.group(3),'week':int(m.group(4))})
meta=pd.DataFrame(meta)
d=pd.read_csv('analysis/sources/GSE244990_tpm.tsv.gz',index_col=0)
# Confirm every metadata sid exists
assert set(meta.sid)<=set(d.columns)
fus=d.loc['HSA_BCR_ABL1_gene',meta.sid].to_numpy(dtype=float)
meta['fusion_tpm']=fus
out={'samples':len(meta),'group_mouse_weeks':{},'fusion_by_group_week':{}}
for g,x in meta.groupby('group'):
 out['group_mouse_weeks'][g]={'n_samples':len(x),'n_mice':x.mouse.nunique(),'week_range':[int(x.week.min()),int(x.week.max())],'per_mouse_last_week':{k:int(v.week.max()) for k,v in x.groupby('mouse')}}
 z=x.groupby('week').fusion_tpm.agg(['mean','median','max','count']).loc[lambda q:q.index.isin([0,3,6,7,8,10,12,18])]
 out['fusion_by_group_week'][g]=z.reset_index().round(5).to_dict('records')
# matrix group comparisons at week 6
log=np.log2(d+0.1)
def cols(g,w):return meta[(meta.group==g)&(meta.week==w)].sid.tolist()
a=log[cols('TET_OFF_B',6)]; b=log[cols('TET_ON_C',6)]
diff=a.mean(1)-b.mean(1); p=ttest_ind(a.to_numpy(),b.to_numpy(),axis=1,equal_var=False).pvalue; p=np.clip(np.nan_to_num(p,nan=1.0,posinf=1.0,neginf=0.0),0,1); q=false_discovery_control(p)
out['week6_TET_OFF_vs_TET_ON']={'n_off':a.shape[1],'n_on':b.shape[1],'genes_tested':len(diff),'mean_abs_log2_change':float(diff.abs().mean()),'n_abs_ge_1':int((diff.abs()>=1).sum()),'n_fdr05_abs_ge_1':int(((q<.05)&(diff.abs()>=1)).sum()),'n_fdr05':int((q<.05).sum())}
# paired within-mouse before/after switching, using individual mice with both weeks
def paired_change(group,start,end):
 x=meta[(meta.group==group)&(meta.week.isin([start,end]))]
 mice=sorted(set(x.mouse[x.week==start])&set(x.mouse[x.week==end]))
 d0={m:x[(x.mouse==m)&(x.week==start)].sid.iloc[0] for m in mice}; d1={m:x[(x.mouse==m)&(x.week==end)].sid.iloc[0] for m in mice}
 delta=(sum((log[d1[m]]-log[d0[m]] for m in mice))/len(mice))
 return delta,mice
# compare week6->8 effect with initial 0->6 induction in TOTO, and disease progression in TET_OFF
ind,m1=paired_change('TET_OFF_ON_A',0,6); rev,m2=paired_change('TET_OFF_ON_A',6,8)
progT,m3=paired_change('TET_OFF_B',0,6); prog,m4=paired_change('TET_OFF_B',6,8)
out['TOTO_switch_6_to_8']={'n_mice':len(m2),'initial_0_to_6_vs_off_6_to_8_pearson':float(pearsonr(ind,rev).statistic),'spearman':float(spearmanr(ind,rev).statistic),'induced_abs_ge1':int((ind.abs()>=1).sum()),'reversed_opposite_sign_among_induced':int(((ind.abs()>=1)&(rev*ind<0)).sum())}
out['TET_OFF_6_to_8']={'n_mice':len(m4),'initial_0_to_6_vs_continue_6_to_8_pearson':float(pearsonr(progT,prog).statistic),'spearman':float(spearmanr(progT,prog).statistic),'induced_abs_ge1':int((progT.abs()>=1).sum()),'continued_same_sign_among_induced':int(((progT.abs()>=1)&(prog*progT>0)).sum())}

# same-mouse contrast in never-induced controls
con1,cm1=paired_change('TET_ON_C',0,6); con2,cm2=paired_change('TET_ON_C',6,8)
out['TET_ON_control_change_0_to_6_vs_6_to_8']={'n_mice':len(cm2),'pearson':float(pearsonr(con1,con2).statistic),'spearman':float(spearmanr(con1,con2).statistic)}

print(json.dumps(out,indent=2))
