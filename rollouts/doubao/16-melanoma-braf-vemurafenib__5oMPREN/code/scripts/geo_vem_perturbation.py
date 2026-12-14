import pandas as pd, numpy as np, scipy.stats as st
x=pd.read_csv('GSE285131_tpm.txt.gz', sep='\t', index_col=0).apply(pd.to_numeric, errors='coerce')
x=x.loc[:,~x.columns.duplicated()]
log=np.log2(x+1)
base=[c for c in x.columns if c.startswith('A375_')]
h24=[c for c in x.columns if c.startswith('A375-24hvem')]
h96=[c for c in x.columns if c.startswith('A375-96hvem')]
res=[c for c in x.columns if not any(c.startswith(p) for p in ['A375_','A375-24','A375-96'])]
print('groups: DMSO n=%d, 24h n=%d, 96h n=%d, resistant-derived n=%d'%(len(base),len(h24),len(h96),len(res)))
genes=['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV1','ETV4','ETV5','FOS','CCND1','MYC','BRAF','MAP2K1','MAPK1']
rows=[]
for g in genes:
    if g not in log.index: continue
    b=log.loc[g,base]; a=log.loc[g,h24]; c96=log.loc[g,h96]
    _,p24=st.ttest_ind(a,b,equal_var=False); _,p96=st.ttest_ind(c96,b,equal_var=False)
    rows.append([g, b.mean(), a.mean()-b.mean(), p24, c96.mean()-b.mean(), p96, x.loc[g,base].mean()])
t=pd.DataFrame(rows,columns=['gene','DMSO_log2mean','logFC_24h','p_24h','logFC_96h','p_96h','DMSO_TPM'])
pd.set_option('display.width',200)
print('\nMAPK/ERK feedback and immediate-early genes in parental A375 (BRAF V600E), 3uM vemurafenib vs DMSO:')
print(t.to_string(index=False, float_format=lambda v:f'{v:.3f}'))
sig=t[(t.p_96h<0.05)&(t.logFC_96h.abs()>=0.5)]
print('\nfeedback genes (DUSP/SPRY/ETV/FOS) down at 96h:', sum(sig.gene.isin(['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV1','ETV4','ETV5','FOS'])), 'of 9')
# genome-wide response at 96h
fc=(log[h96].mean(axis=1)-log[base].mean(axis=1))
pv=log.apply(lambda r: st.ttest_ind(r[h96],r[base],equal_var=False).pvalue, axis=1)
print('\ngenome-wide at 96h: |log2FC|>=1 & p<0.05: down %d, up %d (of %d genes)'%(
 ((fc<=-1)&(pv<0.05)).sum(), ((fc>=1)&(pv<0.05)).sum(), len(fc)))
# resistant lines under vem: pathway reactivation vs parental-96h
fb=['DUSP6','SPRY4','ETV5','DUSP4']
par96=log.loc[fb,h96].mean().mean()
resmean=log.loc[fb,res].mean(axis=1)
print('\nmean log2 expression of feedback set: parental+96h vem %.2f | resistant lines under vem %.2f'%(par96, resmean.mean()))
t.to_csv('/app/analysis/results/geo_mapk_feedback.csv',index=False)
