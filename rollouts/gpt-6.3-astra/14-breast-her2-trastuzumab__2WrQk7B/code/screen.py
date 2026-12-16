import pandas as pd,numpy as np,scipy.stats as st,io
rng=np.random.default_rng(208)
def get(f):
 with open(f+'.csv') as x:return pd.read_csv(io.StringIO(next(x)+''.join(l for l in x if l.startswith('"ERBB2 (2064)"'))),index_col=0).iloc[0]
d=pd.concat([get('oldcn'),get('oldrna')],axis=1,keys=['cn','rna']).filter(like='_BREAST',axis=0).dropna();d['high']=d.cn>=2;print('base',d.groupby('high').rna.agg(['size','median']),st.spearmanr(d.cn,d.rna))
ng=['GRB7','MIEN1','STARD3','PGAP3'];genes=['ERBB2','ERBB3']+ng
def test(x,g):
 a=x[g].dropna().values;b=x[~g].dropna().values
 if not len(a)*len(b):return
 diff=lambda x:np.median(rng.choice(x,(10000,len(x))),axis=1)
 print(x.name,len(a),len(b),'median',np.round([np.median(a),np.median(b)],3),'diffCI',np.round(np.quantile(diff(a)-diff(b),[.025,.975]),3),'p %.4g'%st.mannwhitneyu(a,b).pvalue)
def analyze(x,mp,key):
 x=x.T.join(d,how='inner').T;z=x.loc[x.index.intersection(mp.index)].astype(float);g=z.groupby(mp).median().T;g['local']=g[g.columns.intersection(ng)].median(axis=1);g['contrast']=g.ERBB2-g.local;g=g.join(d);print(key);print(g[g.high].round(3).to_string());print('rho RNA',st.spearmanr(g.rna,g.ERBB2));
 for i in g.columns[:-3]:test(g[i],g.high)
 print('paired',st.wilcoxon(g.contrast[g.high]));test(g.ERBB2,g.rna>=2.5)
 for i in z.index[mp.loc[z.index]=='ERBB2']:test(z.loc[i],g.high)
 g.to_csv(key+'.csv');return g
m=pd.read_csv('Model.csv').set_index('ModelID');s=pd.read_csv('ScreenSequenceMap.csv').query('Library=="Avana" and PassesQC and not ExcludeFromCRISPRCombined').set_index('SequenceID');s=s.join(m[['CCLEName','OncotreeLineage','PatientID']],on='ModelID');s=s[s.OncotreeLineage=='Breast'];v=pd.read_csv('guides.csv',index_col=0);print('guide dimensions NA',v.shape,v.isna().sum().sum());v=v.dropna(axis=1);v=v.T.groupby(s.CCLEName).mean().T;mp=pd.read_csv('AvanaGuideMap.csv').query('UsedByChronos').set_index('sgRNA').Gene.str.split().str[0];a=analyze(v,mp,'cas');print('patient ids',s[s.CCLEName.isin(a.index)].PatientID.nunique(),len(a))
b=pd.read_csv('mar.csv',index_col=0);mp=pd.read_csv('map.csv');mp=mp[~mp['Barcode Sequence'].duplicated(False)].set_index('Barcode Sequence')['Gene Symbol'];mp=mp[mp.isin(genes)];print(mp.loc[mp.index.intersection(b.index)].value_counts());b=b-b.median();r=analyze(b,mp,'hair');print('overlap',a.index.intersection(r.index).size)
ids=m.dropna(subset=['CCLEName']).drop_duplicates('CCLEName').set_index('CCLEName').PatientID
for g in [a,r]:
 print('missing ids',g.index.difference(ids.index));gg=g.groupby(ids.reindex(g.index).fillna(pd.Series(g.index,index=g.index))).median();print('donor medians');test(gg.ERBB2,gg.cn>=2);test(gg.contrast,gg.cn>=2)
mp=pd.read_csv('map.csv');mp=mp[~mp['Barcode Sequence'].duplicated(False)].set_index('Barcode Sequence')['Gene Symbol'];z=b[r.index].groupby(mp).median();z=z[b[r.index].groupby(mp).size()>=4].dropna();delta=z.loc[:,r.high].median(axis=1)-z.loc[:,~r.high].median(axis=1);print('gene count, rank, top',len(z),delta.rank()['ERBB2'],delta.nsmallest(8));print('test ERBB2 in ER and TNBC strata vs high');meta=pd.read_csv('samples.csv',index_col=0).Marcotte_subtype_three_receptor;print(pd.crosstab(meta,r.high));
for k in ['ER','TNBC']:
 u=r[r.high|(meta.reindex(r.index)==k)];test(u.ERBB2,u.high)
print('with nonoverlap');u=r[~r.index.isin(a.index)];test(u.ERBB2,u.high)
