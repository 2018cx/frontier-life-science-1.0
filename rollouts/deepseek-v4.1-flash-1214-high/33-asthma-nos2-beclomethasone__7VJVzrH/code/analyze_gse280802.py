import pandas as pd,numpy as np,glob,os,re
from scipy.stats import t as tdist
from statsmodels.stats.multitest import multipletests
files=glob.glob('/app/analysis/data/GSE280802/counts/*.gz')
D={}; meta=[]
for f in sorted(files):
 n=os.path.basename(f)
 # group is text before _rep
 if 'CM1400W_' in n: label='CM1400W'
 elif '1400W_' in n: label='I'
 elif 'CM_' in n: label='C'
 elif 'UNT_' in n: label='U'
 else: raise ValueError(n)
 sample=n.split('_')[0]
 D[sample]=pd.read_csv(f,sep='\t',header=None,index_col=0)[1]
 meta.append({'sample':sample,'label':label})
Xc=pd.DataFrame(D);meta=pd.DataFrame(meta).set_index('sample').loc[Xc.columns]
lib=Xc.sum(axis=0); cpm=Xc/lib*1e6
Y=np.log2(cpm+1)
# expressed genes; at least 10 counts in 4 samples
keep=(Xc.ge(10).sum(axis=1)>=4)&(Xc.sum(axis=1)>=40); Y=Y.loc[keep]; Xc=Xc.loc[keep]
cyto=meta.label.isin(['C','CM1400W']).astype(float).values
inh=meta.label.isin(['I','CM1400W']).astype(float).values
A=np.column_stack([np.ones(16),cyto,inh,cyto*inh])
Yv=Y.values.T; coef,resid,rank,s=np.linalg.lstsq(A,Yv,rcond=None); fitted=A@coef; rss=((Yv-fitted)**2).sum(axis=0); df=16-4; s2=rss/df; xtxinv=np.linalg.inv(A.T@A); se=np.sqrt(s2[:,None]*np.diag(xtxinv)[None,:]); tt=coef.T/se; p=2*tdist.sf(np.abs(tt),df)
names=['Intercept','Cytokine','Inhibitor','Interaction']; R=pd.DataFrame(coef.T,index=Y.index,columns=names)
for j,n in enumerate(names):
 R[n+'_se']=se[:,j];R[n+'_t']=tt[:,j];R[n+'_p']=p[:,j];R[n+'_q']=multipletests(p[:,j],method='fdr_bh')[1]
print('expressed/tested genes',len(R),'samples',meta.label.value_counts().to_dict())
# NOS2 verified ENSG id
g='ENSG00000007171'; r=R.loc[g]
print('NOS2 log2CPM group means:',Y.loc[g].groupby(meta.label).mean().round(3).to_dict())
print('NOS2 cytokine beta %.3f p %.3g q %.3g; inhibitor beta %.3f p %.3g; interaction %.3f p %.3g'%(r['Cytokine'],r['Cytokine_p'],r['Cytokine_q'],r['Inhibitor'],r['Inhibitor_p'],r['Interaction'],r['Interaction_p']))
print('FDR<.05 counts: cytokine',int((R.Cytokine_q<.05).sum()),'inhibitor',int((R.Inhibitor_q<.05).sum()),'interaction',int((R.Interaction_q<.05).sum()))
# interaction genes sorted
R['abs_interaction']=R.Interaction.abs()
top=R[R.Interaction_q<.05].sort_values('Interaction',ascending=False)
print('Top positive interaction (inhibitor raises expression specifically during cytokines):')
print(top.head(15)[['Interaction','Interaction_p','Interaction_q','Inhibitor','Cytokine']].round(4).to_string())
print('Top negative interaction:')
print(top.tail(15)[['Interaction','Interaction_p','Interaction_q','Inhibitor','Cytokine']].round(4).to_string())
# Control summaries for significant interaction genes: count those also significant in inhibitor-only main term
sig=R.index[R.Interaction_q<.05]
print('Of',len(sig),'interaction FDR genes,',int((R.loc[sig,'Inhibitor_q']<.05).sum()),'also have main inhibitor FDR<.05')
R.to_csv('/app/analysis/gse280802_results_all_genes.tsv',sep='\t')
top.to_csv('/app/analysis/gse280802_interaction_fdr05.tsv',sep='\t')
print('\nSelected interaction genes annotated:')
labs={'ENSG00000007908':'SELE','ENSG00000138755':'CXCL9','ENSG00000134240':'HMGCS2','ENSG00000137573':'SULF1','ENSG00000179826':'MRGPRX3'}
for g in labs:
 idx=Y.index.get_loc(g); c=coef[:,idx]; cov=s2[idx]*xtxinv; v=np.array([0,0,1,1]); est=float(v@c); se2=float(v@cov@v)**.5; pv=2*tdist.sf(abs(est/se2),df)
 means=Y.loc[g].groupby(meta.label).mean()
 print(labs[g],g,'means',means.round(3).to_dict(),'cytokine-context 1400W log2 effect',round(est,3),'p',f'{pv:.3g}','interaction q',f'{R.loc[g,"Interaction_q"]:.3g}')
