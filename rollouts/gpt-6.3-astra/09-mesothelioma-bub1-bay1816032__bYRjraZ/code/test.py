import numpy as np,pandas as pd,sys
from scipy.stats import spearmanr,mannwhitneyu,wilcoxon
m=pd.read_csv('Model.csv').set_index('ModelID');s=pd.read_csv('ScreenSequenceMap.csv').query('Library=="Avana" and PassesQC and not ExcludeFromCRISPRCombined and Days==21 and DrugTreated==False').set_index('SequenceID');g=pd.read_csv('AvanaGuideMap.csv').query('UsedByChronos and nAlignments==1').set_index('sgRNA').Gene
x=pd.concat([pd.read_csv(k,index_col=0) for k in ['baseline.csv',sys.argv[1]]]);x=x[~x.index.duplicated()].loc[lambda d:d.index.isin(g.index)];g=g.loc[x.index];b=g[g=='BUB1 (699)'].index;print(x.shape,len(s),x.loc[b,x.columns[-3:]].to_string());s=s.loc[s.index.intersection(x.columns)];r=np.log2((x[s.index]+1)/(x['pDNA_batch_'+s.pDNABatch].values+1));r=r-r.median();v=r.T.groupby(s.ModelID).mean();d=v.T.groupby(g.str.split().str[0]).median().T
for k in ['Nonessential','CommonEssential']:
 ids=g[g.isin(pd.read_csv('Achilles'+k+'Controls.csv').Gene)&~g.str.split().str[0].isin('BUB1 MAD1L1 MAD2L1 TTK BUB3 BUB1B PLK1 CDK1 KIF11'.split())].index;print(k,len(ids));d[k]=v[ids].median(axis=1)
a=pd.read_csv('OmicsDefaultModelProfiles.csv').query('ProfileType=="dna"').set_index('ModelID').join(pd.read_csv('OmicsSignaturesProfile.csv',index_col=0),on='ProfileID');d=d.join(m[['PatientID','CellLineName','OncotreePrimaryDisease']]).join(a[['Aneuploidy','Ploidy']]);p=d.OncotreePrimaryDisease=='Pleural Mesothelioma';print('N,patients',p.sum(),d[p].PatientID.nunique(),(~p).sum());print(v.loc[p,b].median(),(v.loc[p,b]<0).sum());print(d.loc[p,['CellLineName','BUB1','Nonessential','CommonEssential','Aneuploidy']].round(3).to_string());print('medians MPM and rest',d[p].BUB1.median(),d[~p].BUB1.median(),mannwhitneyu(d[p].BUB1,d[~p].BUB1));print('paired',wilcoxon(d[p].BUB1-d[p].Nonessential));print('guide loo',[v.loc[p,b.drop(i)].median(axis=1).median() for i in b]);
if 'MAD1L1' in d:
 sac='MAD1L1 MAD2L1 BUB3 BUB1B TTK'.split();mit='PLK1 CDK1 KIF11'.split();d['SAC']=d[sac].mean(axis=1);d['Mitosis']=d[mit].mean(axis=1);print('medians',d.loc[p,sac+mit].median());print(g.str.split().str[0].value_counts().reindex(sac+mit));
for k in ['Aneuploidy','SAC','Mitosis','CommonEssential']:
 if k not in d:continue
 for group in [p,~p]:
  z=d[group].dropna(subset=[k,'BUB1','CommonEssential']);print(k,len(z),spearmanr(z.BUB1,z[k]));
  if k!='CommonEssential':
   w=z[['BUB1',k]].rank().values;co=np.c_[np.ones(len(z)),z.CommonEssential.rank()];res=w-co@np.linalg.lstsq(co,w,rcond=None)[0];print('partial',np.corrcoef(res.T)[0,1])
d.to_csv('scores.csv');v[b].to_csv('guide.csv')
import statsmodels.formula.api as sm
print(d.loc[p,['BUB1','Nonessential','CommonEssential']].median(),(d.loc[p,'BUB1']<0).sum(),(d.loc[~p,'BUB1']<0).mean());d['MPM']=p.astype(int);d['batch']=s.groupby('ModelID').pDNABatch.first();print(d[p].batch.value_counts());print(sm.ols('BUB1 ~ MPM + CommonEssential + Nonessential + C(batch)',d).fit(cov_type='HC3').summary().tables[1]);print(m.loc[d.index].OncotreePrimaryDisease.str.contains('normal|non.cancer',case=False).sum());print('replicates',s.ModelID.isin(d[p].index).sum());print('pDNA min',x.loc[b].iloc[:,-3:].min().min())
