import gzip,re,pandas as pd,numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
titles=[]
with gzip.open('/app/analysis/GSE140900_matrix2.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!Sample_title'):titles=[x.strip().strip('"') for x in l.rstrip().split('\t')[1:]]
x=pd.read_csv('/app/analysis/GSE140900_counts_1.txt.gz',sep='\t',dtype={'ID':str});mp={}
for c in x.columns[1:]:
 m=re.search(r'\.(\d{6})\.',c)
 if m:mp[m.group(1)]=c
cols=[];groups=[];use=[]
for t in titles:
 a=t.split(':')[0]
 if a not in mp:continue
 use.append(t);cols.append(mp[a])
 if 'Saline' in t:g='saline'
 elif 'no Ab' in t:g='hdm_none'
 elif 'control hIgG' in t:g='hdm_higg'
 elif 'control mIgG' in t:g='hdm_migg'
 elif 'IL4Ra Ab' in t:g='il4r_ab'
 elif 'IL4 Ab' in t:g='il4_ab'
 elif 'IL13Ra2' in t:g='il13_trap'
 else:raise ValueError(t)
 groups.append(g)
c=x[['ID']+cols].set_index('ID');c.columns=use;lib=c.sum(axis=0);lc=np.log2(c.divide(lib,axis=1)*1e6+1);keep=c.mean(axis=1)>=5;c=c[keep];lc=lc[keep]
def dg(a,b=None):
 ia=[i for i,g in enumerate(groups) if g==a];ib=[i for i,g in enumerate(groups) if g==b]
 va=lc.iloc[:,ia];vb=lc.iloc[:,ib];_,p=ttest_ind(va,vb,axis=1,equal_var=False,nan_policy='omit')
 d=pd.DataFrame({'log2CPM_diff':va.mean(axis=1)-vb.mean(axis=1),'p':p,'mean_count_a':c.iloc[:,ia].mean(axis=1),'mean_count_b':c.iloc[:,ib].mean(axis=1)});d['fdr']=multipletests(d.p.fillna(1),method='fdr_bh')[1];return d
D={'il4r':dg('il4r_ab','hdm_higg'),'il4':dg('il4_ab','hdm_higg'),'il13':dg('il13_trap','hdm_migg'),'hdm':dg('hdm_higg','saline')}
print('samples',len(use),pd.Series(groups).value_counts().to_dict(),'genes',len(c))
for k,d in D.items():print(k,'FDR<.05',int((d.fdr<.05).sum()),'abs>.5 FDR<.05',int(((d.fdr<.05)&(d.log2CPM_diff.abs()>.5)).sum()))
for k,d in D.items():d.sort_values('p').to_csv('/app/analysis/GSE140900_'+k+'_all.tsv',sep='\t')
T={'16190':'Il4r','16163':'Il13','16189':'Il4','16191':'Il5','20292':'Ccl11','20295':'Ccl17','20299':'Ccl22','20231':'Ccl24','54108':'Ccl26','20296':'Ccl2','20307':'Ccl8','20306':'Ccl7','14825':'Cxcl1','16193':'Il6','20613':'Snai1','20201':'S100a8','20202':'S100a9','20852':'Stat6','12703':'Socs1','12702':'Socs3','16164':'Il13ra1','16165':'Il13ra2','50706':'Postn','17806':'Muc5ac','74180':'Muc5b','23844':'Clca1'}
for id,sym in T.items():
 if id in D['il4r'].index:
  a=D['il4r'].loc[id];h=D['hdm'].loc[id];print(sym,'HDM',round(h.log2CPM_diff,2),'IL4R block',round(a.log2CPM_diff,2),'p',f'{a.p:.2g}','fdr',f'{a.fdr:.2g}')
module=['16163','20292','20295','20299','20307','20306','12702','16165','16193','14825']
z=lc.loc[module].apply(lambda r:(r-r.mean())/r.std(ddof=1),axis=1).mean(axis=0);score=pd.DataFrame({'score':z.values,'group':groups,'batch':[t.split(':')[0][:3] for t in use]})
print('MODULE')
for g in pd.Series(groups).value_counts().index:print(g,round(score[score.group==g].score.mean(),3),round(score[score.group==g].score.std(),3),sum(score.group==g))
for a,b in [('il4r_ab','hdm_higg'),('il4_ab','hdm_higg'),('il13_trap','hdm_migg')]:
 x1=score[score.group==a].score;y=score[score.group==b].score;print('contrast',a,b,round(x1.mean()-y.mean(),3),f'{ttest_ind(x1,y,equal_var=False).pvalue:.3g}')

for b in ['876','901']:
 a=score[(score.group=='il4r_ab')&(score.batch==b)].score;c=score[(score.group=='hdm_higg')&(score.batch==b)].score;print('batch',b,'n',len(a),len(c),'diff',round(a.mean()-c.mean(),3),'p',f'{ttest_ind(a,c,equal_var=False).pvalue:.3g}')
