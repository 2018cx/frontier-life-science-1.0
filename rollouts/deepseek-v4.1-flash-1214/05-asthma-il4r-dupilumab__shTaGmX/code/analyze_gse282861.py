import gzip,re,pandas as pd,numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
# sample metadata
titles=[]
with gzip.open('/app/analysis/GSE282861_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!Sample_title'):
   titles=[x.strip().strip('"') for x in l.rstrip().split('\t')[1:]]
# counts columns
x=pd.read_csv('/app/analysis/GSE282861_counts_mm.txt.gz',sep='\t',dtype={'ID':str})
# map count column animal numeric to metadata animal id
colmap={}
for c in x.columns[1:]:
 m=re.search(r'\.(\d{6})\.',c); 
 if m: colmap[m.group(1)]=c
cols=[];groups=[]
for t in titles:
 animal=t.split('_')[0];cols.append(colmap[animal])
 if 'Saline' in t:g='saline_none'
 elif 'HDM11wk' in t:g='hdm11_none'
 elif 'anti-IL33+anti-IL4Ra' in t:g='combo'
 elif 'anti-IL4Ra+isotype' in t:g='il4r_block'
 elif 'anti-IL33+isotype' in t:g='il33_block'
 elif 'isotype' in t:g='isotype'
 else:g='hdm19_none'
 groups.append(g)
c=x[['ID']+cols].set_index('ID');c.columns=titles
lib=c.sum(axis=0);lc=np.log2(c.divide(lib,axis=1)*1e6+1)
# retain expressed genes
keep=(c.mean(axis=1)>=5);lc=lc[keep];c=c[keep]
def diff(a,b):
 va=lc[[i for i,t in enumerate(titles) if titles[i].startswith(a)]]
 vb=lc[[i for i,t in enumerate(titles) if titles[i].startswith(b)]]
 stat,p=ttest_ind(va,vb,axis=1,equal_var=False,nan_policy='omit')
 d=pd.DataFrame({'log2CPM_diff':va.mean(axis=1)-vb.mean(axis=1),'p':p,'mean_count_a':c[va.columns].mean(axis=1),'mean_count_b':c[vb.columns].mean(axis=1)})
 d['fdr']=multipletests(d.p.fillna(1),method='fdr_bh')[1];return d
D={}
# make group-based helper from groups
def diffg(a,b):
 idxa=[i for i,g in enumerate(groups) if g==a];idxb=[i for i,g in enumerate(groups) if g==b]
 va=lc.iloc[:,idxa];vb=lc.iloc[:,idxb]
 stat,p=ttest_ind(va,vb,axis=1,equal_var=False,nan_policy='omit')
 d=pd.DataFrame({'log2CPM_diff':va.mean(axis=1)-vb.mean(axis=1),'p':p,'mean_count_a':c.iloc[:,idxa].mean(axis=1),'mean_count_b':c.iloc[:,idxb].mean(axis=1)})
 d['fdr']=multipletests(d.p.fillna(1),method='fdr_bh')[1];return d
D['hdm_vs_saline']=diffg('isotype','saline_none');D['anti_il4r']=diffg('il4r_block','isotype');D['anti_il33']=diffg('il33_block','isotype');D['combo']=diffg('combo','isotype')
print('samples',len(titles),pd.Series(groups).value_counts().to_dict(),'expressed genes',len(c))
for k,d in D.items():print(k,'FDR<.05',int((d.fdr<.05).sum()),'absLFC>.5 & FDR<.05',int(((d.fdr<.05)&(d.log2CPM_diff.abs()>.5)).sum()))
D['anti_il4r'].sort_values('p').to_csv('/app/analysis/GSE282861_anti_il4r_all.tsv',sep='\t')
for k,d in D.items():d.sort_values('p').to_csv('/app/analysis/GSE282861_'+k+'_all.tsv',sep='\t')
# targeted Entrez mouse symbols
T={'16190':'Il4r','16163':'Il13','16189':'Il4','16191':'Il5','20292':'Ccl11','20295':'Ccl17','20299':'Ccl22','20231':'Ccl24','54108':'Ccl26','20296':'Ccl2','20307':'Ccl8','20306':'Ccl7','14825':'Cxcl1','16193':'Il6','20613':'Snai1','20201':'S100a8','20202':'S100a9','20852':'Stat6','12703':'Socs1','12702':'Socs3','16164':'Il13ra1','16165':'Il13ra2','50706':'Postn','17806':'Muc5ac','74180':'Muc5b','23844':'Clca1'}
for id,sym in T.items():
 if id in D['anti_il4r'].index:
  a=D['anti_il4r'].loc[id];h=D['hdm_vs_saline'].loc[id];print(sym,id,'HDM',round(h.log2CPM_diff,2),'block',round(a.log2CPM_diff,2),'p',f'{a.p:.2g}')
# prespecified type-2 inflammation module, chosen from named cytokines/eosinophil chemokines before treatment contrast
module=['16163','20292','20295','20299','20307','20306','12702','16165','16193','14825']
z=lc.loc[module].apply(lambda r:(r-r.mean())/r.std(ddof=1),axis=1).mean(axis=0)
score=pd.DataFrame({'score':z.values,'group':groups,'title':titles})
print('MODULE scores')
for g in ['saline_none','isotype','il4r_block','il33_block','combo']:
 print(g,round(score[score.group==g].score.mean(),3),round(score[score.group==g].score.std(),3))
for g in ['il4r_block','il33_block','combo']:
 a=score[score.group==g].score;b=score[score.group=='isotype'].score
 from scipy.stats import ttest_ind
 print('contrast',g,'diff',round(a.mean()-b.mean(),3),'p',f'{ttest_ind(a,b,equal_var=False).pvalue:.3g}')
