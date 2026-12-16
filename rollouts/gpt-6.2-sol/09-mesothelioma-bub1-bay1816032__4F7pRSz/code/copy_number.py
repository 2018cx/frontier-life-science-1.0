from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf

raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
profiles=pd.read_csv(raw/'OmicsDefaultModelProfiles.csv').query('ProfileType=="dna"')[['ProfileID','ModelID']]
segments=pd.read_csv(raw/'OmicsAbsoluteCNSegmentsProfile.csv').merge(profiles,on='ProfileID',validate='many_to_one')
segments=segments.dropna(subset=['SegmentAbsoluteCN']).assign(CN=lambda d:d.SegmentAbsoluteCN.round().astype(int))
bands=pd.read_csv(raw/'cytoBand.txt.gz',sep='\t',header=None,names=['chr','low','high','band','stain'])
bands=bands[bands.chr.str.match(r'^chr([1-9]|1[0-9]|2[0-2])$')]
arms=bands[bands.stain!='acen'].assign(arm=lambda d:d.band.str[0]).groupby(['chr','arm']).agg(low=('low','min'),high=('high','max')).reset_index()
arms=arms.assign(Chromosome=lambda d:d.chr.str[3:].astype(int))
arms=arms[~(arms.Chromosome.isin([13,14,15,21,22])&arms.arm.eq('p'))]
assert len(arms)==39
results=[]
for a in arms.itertuples(index=False):
    x=segments.loc[segments.Chromosome.eq(a.Chromosome),['ModelID','Start','End','CN']].copy()
    x['bases']=(np.minimum(x.End,a.high)-np.maximum(x.Start,a.low)).clip(lower=0)
    x=x[x.bases.gt(0)].groupby(['ModelID','CN']).bases.sum().reset_index()
    x['arm']=f'{a.Chromosome}{a.arm}'
    x['length']=a.high-a.low
    results.append(x)
weights=pd.concat(results,ignore_index=True)
weights['covered']=weights.groupby(['ModelID','arm']).bases.transform('sum')
weights['fraction']=weights.bases/weights.covered
ball=weights.groupby(['ModelID','CN']).bases.sum().reset_index().sort_values(['ModelID','CN'])
ball['cdf']=ball.groupby('ModelID').bases.cumsum()/ball.groupby('ModelID').bases.transform('sum')
baseline=ball[ball.cdf.ge(.5)].groupby('ModelID').first().CN.rename('medianCN')
single=weights.loc[weights.groupby(['ModelID','arm']).bases.idxmax()].join(baseline,on='ModelID')
single=single[single.covered.ge(.60*single.length)&single.fraction.ge(.70)]
single['altered']=single.CN.ne(single.medianCN)
score=single.groupby('ModelID').altered.agg(AlteredArms='sum',CallableArms='count').join(baseline)
score['ArmFraction']=score.AlteredArms/score.CallableArms
score.loc[score.CallableArms.lt(30),'ArmFraction']=np.nan
local=segments.loc[segments.Chromosome.eq(2)&segments.Start.le(110664000)&segments.End.gt(110664000),['ModelID','SegmentAbsoluteCN']].drop_duplicates('ModelID').set_index('ModelID').SegmentAbsoluteCN.rename('BUB1LocalCN')
score=score.join(local)
score.to_csv(out/'segment_arm_scores.csv')
raw_guide=pd.read_csv(out/'avana_adjusted_by_model.csv',index_col=0).rename(columns={'BUB1 guide median':'BUB1Guide'})
sig=pd.read_csv(raw/'OmicsSignatures.csv',index_col=0)
z=raw_guide.join(score).join(sig.Aneuploidy)
print('arm score callable models',score.ArmFraction.count(),'callable arm count quartiles',score.CallableArms.quantile([.25,.50,.75]).to_dict())
for label,d in [('MPM',z[z.MPM]),('non-MPM',z[~z.MPM])]:
    for y,x in [('Aneuploidy','ArmFraction'),('BUB1Guide','ArmFraction'),('BUB1Guide','Aneuploidy'),('BUB1Guide','BUB1LocalCN')]:
        p=d[[y,x]].dropna(); s=spearmanr(p[y],p[x]); print(label,y,x,len(p),round(s.statistic,3),round(s.pvalue,5))
    p=d[['BUB1Guide','ArmFraction','BUB1LocalCN','PositiveControl']].dropna()
    model=smf.ols('BUB1Guide ~ ArmFraction + BUB1LocalCN + PositiveControl',p).fit(cov_type='HC3')
    print(label,'adjusted raw guide associations',len(p),model.summary2().tables[1].round(4).to_string())
