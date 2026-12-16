from pathlib import Path
import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.formula.api as smf

raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
models=pd.read_csv(raw/'Model.csv').set_index('ModelID')
metadata=['CellLineName','PatientID','OncotreeLineage','OncotreePrimaryDisease','OncotreeSubtype']
copy=pd.read_csv(raw/'OmicsSignatures.csv',index_col=0)
growth=pd.read_csv(raw/'CRISPRInferredModelGrowthRate.csv',index_col=0)['Achilles-Avana-2D'].rename('AvanaGrowth')
pos=set(pd.read_csv(raw/'AchillesCommonEssentialControls.csv').Gene)
neg=set(pd.read_csv(raw/'AchillesNonessentialControls.csv').Gene)
selected=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','CDC20','NDC80','PLK1','AURKB','KIF11','RPA3','PCNA','MKI67','HPRT1','NF2','RPL4','GAPDH','TOP2A']
header=pd.read_csv(raw/'CRISPRGeneEffect.csv',nrows=0).columns
symbols={name.split(' (')[0]:name for name in header if ' (' in name}
columns={symbols[g] for g in selected if g in symbols}
effect=pd.read_csv(raw/'CRISPRGeneEffect.csv',usecols=lambda col:col=='Unnamed: 0' or col in pos|neg|columns,index_col=0)
d=effect.loc[:,sorted(columns)].rename(columns=lambda g:g.split(' (')[0]).join(models[metadata]).join(copy).join(growth)
d['ControlEssential']=effect[list(set(effect.columns)&pos)].median(axis=1)
d['ControlNonessential']=effect[list(set(effect.columns)&neg)].median(axis=1)
d=d.dropna(subset=['BUB1','OncotreePrimaryDisease'])
d['MPM']=d.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
d['Cancer']=~d.OncotreePrimaryDisease.eq('Non-Cancerous')
assert not d.loc[d.MPM,'PatientID'].duplicated().any()
ms=d.loc[d.MPM]
controls=d.loc[~d.Cancer]
print('screened',len(d),'MPM',len(ms),'normal other tissue',len(controls),'pleura screened',sum(d.OncotreeLineage.eq('Pleura')))
print('normal models present',controls[['CellLineName','OncotreeLineage']].to_records(index=False).tolist())
normal_query=r'MeT.?5A|LP.?9|mesothelial|NP[1-4]'
print('pleural normal candidates from model annotations',models[['CellLineName','StrippedCellLineName','OncotreePrimaryDisease','PublicComments']].apply(lambda c:c.str.contains(normal_query,case=False,na=False)).any(axis=1).loc[lambda m:m].index.tolist())
print('control panel sizes',len(set(effect.columns)&pos),len(set(effect.columns)&neg))
print('essential anchors present',[(g,symbols.get(g) in pos,symbols.get(g) in neg) for g in ['BUB1','PCNA','MAD2L1']])
print('MPM individual scores',ms[['CellLineName','BUB1','ControlEssential','ControlNonessential','Aneuploidy','Ploidy','WGD']].round(3).sort_values('BUB1').to_string())
for label,grp in [('MPM',ms),('Other cancers',d[d.Cancer&~d.MPM]),('Other lung cancers',d[d.Cancer&d.OncotreeLineage.eq('Lung')]),('Other non-cancerous',controls)]:
    values=grp.BUB1
    print(label,'n',len(values),'avg',round(values.mean(),3),'median',round(values.median(),3),'IQR',values.quantile([.25,.75]).round(3).tolist(),'min,max',np.round([values.min(),values.max()],3),'median scale controls',grp[['ControlEssential','ControlNonessential']].median().round(3).to_dict())
    if label!='MPM' and len(values)>1:
        interval=stats.ttest_ind(ms.BUB1,values,equal_var=False).confidence_interval()
        perm=stats.permutation_test((ms.BUB1.values,values.values),lambda a,b,axis:np.mean(a,axis=axis)-np.mean(b,axis=axis),n_resamples=19999,batch=256,random_state=439)
        print('MPM minus comparator mean, 95% Welch CI, Mann-Whitney p, permutation p',round(ms.BUB1.mean()-values.mean(),4),np.round([interval.low,interval.high],4),round(stats.mannwhitneyu(ms.BUB1,values).pvalue,6),round(perm.pvalue,6))

for label,grp in [('MPM',ms),('All cancer',d[d.Cancer]),('Lung',d[d.Cancer&d.OncotreeLineage.eq('Lung')])]:
    for variable in ['Aneuploidy','CIN','Ploidy']:
        data=grp[['BUB1',variable]].dropna(); result=stats.spearmanr(data.BUB1,data[variable]); print(label,variable,len(data),'Spearman',round(result.statistic,4),f'p={result.pvalue:.6g}')
    a=grp[['BUB1','Aneuploidy']].dropna()
    print(label,'aneuploidy slope per 10 arms',smf.ols('BUB1 ~ I(Aneuploidy / 10)',a).fit(cov_type='HC3').summary2().tables[1].round(4).to_string())
    if label=='MPM':
        rho=[stats.spearmanr(sub.BUB1,sub.Aneuploidy).statistic for i in a.index if len(sub:=a.drop(i))>3]
        exact=stats.permutation_test((a.BUB1.to_numpy(),),lambda x,axis:stats.pearsonr(stats.rankdata(x,axis=axis),stats.rankdata(a.Aneuploidy),axis=axis).statistic,permutation_type='pairings',n_resamples=19999,batch=256,random_state=787)
        print('MPM leave-one-model-out rho range',np.round([min(rho),max(rho)],3),'permutation p',exact.pvalue)
    for cov in ['WGD','AvanaGrowth']:
        a=grp[['BUB1','Aneuploidy',cov,'ControlEssential','OncotreeLineage']].dropna()
        fit=smf.ols(f'BUB1 ~ I(Aneuploidy / 10) + {cov} + ControlEssential'+(' + C(OncotreeLineage)' if label=='All cancer' else ''),a).fit(cov_type='HC3')
        ci=fit.conf_int().loc['I(Aneuploidy / 10)']
        print(label,'adjusted for',cov,'and essential control plus lineage in pan-cancer model',len(a),f'slope={fit.params["I(Aneuploidy / 10)"]:.4f}',np.round(ci.values,4),f'p={fit.pvalues["I(Aneuploidy / 10)"]:.6g}')

for label,grp in [('MPM',ms),('Other cancers',d[d.Cancer&~d.MPM])]:
    print('BUB1 co-dependency correlations',label)
    for symbol in ['BUB1B','BUB3','MAD1L1','MAD2L1','TTK','CDC20','NDC80','PLK1','KIF11','RPA3','PCNA','HPRT1','NF2']:
        z=grp[['BUB1',symbol,'ControlEssential']].dropna()
        x=smf.ols('BUB1 ~ ControlEssential',z).fit().resid
        y=smf.ols(f'{symbol} ~ ControlEssential',z).fit().resid
        print(symbol,len(z),round(stats.spearmanr(z.BUB1,z[symbol]).statistic,3),round(stats.spearmanr(x,y).statistic,3))

segment=pd.read_csv(out/'segment_arm_scores.csv',index_col=0)
avana=pd.read_csv(out/'avana_adjusted_by_model.csv',index_col=0).rename(columns={'BUB1 guide median':'BUB1Guide'})
c=d.join(segment).join(avana[['BUB1Guide','PositiveControl']])
for label,group in [('MPM',c[c.MPM]),('Other cancer',c[c.Cancer&~c.MPM])]:
    for var in ['ArmFraction','BUB1LocalCN','BUB1Guide']:
        z=group[['BUB1',var]].dropna()
        fit=stats.spearmanr(z.BUB1,z[var]); print(label,'Chronos score vs',var,len(z),round(fit.statistic,4),round(fit.pvalue,5))
    z=group[['BUB1','ArmFraction','BUB1LocalCN','ControlEssential']].dropna()
    fit=smf.ols('BUB1 ~ ArmFraction + BUB1LocalCN + ControlEssential',z).fit(cov_type='HC3')
    print(label,'adjusted Chronos arm burden model',len(z),fit.summary2().tables[1].round(4).to_string())
    z=group[['BUB1Guide','PositiveControl']].dropna()
    print(label,'raw BUB1 pDNA ratio summary minus positive-control median',len(z),round((z.BUB1Guide-z.PositiveControl).median(),3))
c.to_csv(out/'dependency_models.csv')
