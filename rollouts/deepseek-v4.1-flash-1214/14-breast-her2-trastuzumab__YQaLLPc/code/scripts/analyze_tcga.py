import json,re,numpy as np,pandas as pd
from scipy.stats import fisher_exact,spearmanr,mannwhitneyu
from sklearn.mixture import GaussianMixture
from sklearn.metrics import roc_auc_score
x=json.load(open('/app/analysis/derived/tcga_xena_raw.json'))
def table(ds):
 d=x[ds]; vals=d['values'][0]['scores'][0]
 return {s[:15]:v for s,v in zip(d['samples'],vals) if v is not None and re.match(r'^TCGA-.+-01',s)}
cnt=table('TCGA-BRCA.star_counts.tsv');tpm=table('TCGA-BRCA.star_tpm.tsv');cn=table('TCGA-BRCA.gene-level_ascat2.tsv')
ids=sorted(set(cnt)&set(cn));d=pd.DataFrame({'id':ids,'log2_count':[cnt[i] for i in ids],'log2_tpm':[tpm[i] for i in ids],'total_cn':[cn[i] for i in ids]})
g=GaussianMixture(2,random_state=0,n_init=20).fit(d[['log2_tpm']]); hi=g.means_.ravel().argmax();d['rna_high']=g.predict(d[['log2_tpm']])==hi
# threshold is intersection of weighted densities
xx=np.linspace(d.log2_tpm.min(),d.log2_tpm.max(),100000);lp=g._estimate_weighted_log_prob(xx[:,None]);cut=xx[np.argmin(abs(lp[:,hi]-lp[:,1-hi]))]
for amp_cut in [5,6,10]:
 d['amp']=d.total_cn>=amp_cut; ct=pd.crosstab(d.amp,d.rna_high);TN,FP,FN,TP=ct.loc[False,False],ct.loc[False,True],ct.loc[True,False],ct.loc[True,True]
 print('\nAMP CUT',amp_cut,'GMM RNA CUT',cut,'N',len(d),'CT rows amp false/true cols rna low/high\n',ct)
 print('amp prevalence',d.amp.mean(),'rna high',d.rna_high.mean(),'OR', (TP*TN)/(max(FP,1)*max(FN,1)),'fisher',fisher_exact([[TP,FP],[FN,TN]]),'spearman CN/RNA',spearmanr(d.total_cn,d.log2_tpm))
 print('metrics sens spec ppv npv',TP/(TP+FN),TN/(TN+FP),TP/(TP+FP),TN/(TN+FN),'auc',roc_auc_score(d.amp,d.log2_tpm))
 print('CN median amp/non',d[d.amp].total_cn.median(),d[~d.amp].total_cn.median(),'RNA med amp/non',d[d.amp].log2_tpm.median(),d[~d.amp].log2_tpm.median(),'wilcox',mannwhitneyu(d[d.amp].log2_tpm,d[~d.amp].log2_tpm))
# primary cut 6
d['amp']=d.total_cn>=6
print('\nQUANTILES',d[['log2_count','log2_tpm','total_cn']].quantile([0,.05,.25,.5,.75,.95,1]).to_string())
print('component weights/means',g.weights_,g.means_.ravel())
print('unamplified high RNA rows');print(d[(~d.amp)&d.rna_high].sort_values('log2_tpm',ascending=False).to_string(index=False))
d.to_csv('/app/analysis/derived/tcga_her2_patient_level.tsv',sep='\t',index=False)
