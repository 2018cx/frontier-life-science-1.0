import pandas as pd,glob,os,gzip,numpy as np,statsmodels.api as sm
files=sorted(glob.glob('/app/analysis/data/GSE122643/counts/*.tsv.gz'))
D={}
meta=[]
for f in files:
 s=os.path.basename(f).split('_')[1][:-7]
 d=pd.read_csv(f,sep='\t',header=None,index_col=0)[1]
 D[s]=d
 # title mapping based on metadata: bec treated unamputated, con vehicle unamp; ba treated amputated, amp vehicle amputated
 drug=1 if s.startswith(('bec','ba')) else 0
 wound=1 if s.startswith(('ba','amp')) else 0
 meta.append({'sample':s,'drug':drug,'wound':wound})
X=pd.DataFrame(D);meta=pd.DataFrame(meta).set_index('sample').loc[X.columns]
lib=X.sum(); cpm=X/lib*1e6; y=np.log2(cpm+1)
gid='ENSDARG00000026925'; raw=X.loc[gid]; val=y.loc[gid]
print('nos2b counts',X.loc['ENSDARG00000031976'].tolist())
print('n',X.shape,'lib million',np.round(lib/1e6,2).tolist())
print('groups:',meta.groupby(['wound','drug']).size().to_dict())
print(pd.DataFrame({'drug':meta.drug,'wound':meta.wound,'raw':raw,'log2cpm':val}).groupby(['wound','drug'])[['raw','log2cpm']].agg(['count','mean','median','std']).round(3).to_string())
# OLS additive effects; interaction
Z=sm.add_constant(meta[['drug','wound']]); m=sm.OLS(val,Z).fit();print('OLS drug beta',m.params.drug,'SE',m.bse.drug,'p',m.pvalues.drug)
Zi=meta[['drug','wound']].copy();Zi['inter']=Zi.drug*Zi.wound;mi=sm.OLS(val,sm.add_constant(Zi)).fit();print('interaction',mi.params['inter'],mi.pvalues['inter'])
# Poisson GLM offset raw counts and drug, wound, plus interaction
Y=raw.astype(float).values
mod=sm.GLM(Y,sm.add_constant(meta[['drug','wound']]),family=sm.families.Poisson(),offset=np.log(lib.values)).fit()
print('Poisson drug RR',np.exp(mod.params.drug),'95CI',np.exp(mod.conf_int().loc['drug'].tolist()),'p',mod.pvalues.drug)
# Exact count ratios and Fisher-style compare by aggregate? report sums/library
for d in [0,1]:
 for w in [0,1]:
  z=meta[(meta.drug==d)&(meta.wound==w)].index;print('d',d,'w',w,'sum raw',raw[z].sum(),'sum lib',lib[z].sum(),'rate',raw[z].sum()/lib[z].sum()*1e6)
print('\nPositive-control GR target genes:')
Z=sm.add_constant(meta[['drug','wound']])
for gid in ['ENSDARG00000028396','ENSDARG00000075666','ENSDARG00000091127','ENSDARG00000025522']:
 yy=np.log2(cpm.loc[gid]+1); mm=sm.OLS(yy,Z).fit(); pm=sm.GLM(X.loc[gid].astype(float).values,Z,family=sm.families.Poisson(),offset=np.log(lib.values)).fit()
 print(gid,'drug beta',round(mm.params.drug,3),'OLS p',f'{mm.pvalues.drug:.3g}','Poisson RR',round(np.exp(pm.params.drug),3),'p',f'{pm.pvalues.drug:.3g}')
