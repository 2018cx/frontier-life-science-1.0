from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,pearsonr,spearmanr
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import HuberRegressor
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from sklearn.metrics import mean_squared_error
p=Path('/app/data/raw');out=Path('/app/analysis/tables');out.mkdir(exist_ok=True)
cols=['BUB1 (699)','BUB1B (701)','MAD1L1 (8379)','MAD2L1 (4085)','TTK (7272)','CDK1 (983)','BUB3 (9184)','CENPE (1062)','AURKA (6790)']
header=pd.read_csv(p/'crispr_gene_effect_24q4.csv',nrows=1).rename(columns={'Unnamed: 0':'ModelID'})
keep=['ModelID']+[x for x in header.columns if x in cols]
x=pd.read_csv(p/'crispr_gene_effect_24q4.csv',usecols=keep,header=0,names=header.columns).rename(columns={header.columns[0]:'model_id',**{c:c.split(' ')[0] for c in cols}})
m=pd.read_csv(p/'model_24q4.csv')
x=x.merge(m[['ModelID','CellLineName','OncotreeLineage','OncotreePrimaryDisease']],left_on='model_id',right_on='ModelID')
x['MPM']=x.OncotreePrimaryDisease=='Pleural Mesothelioma'
print('n models with BUB1',x.BUB1.notna().sum())
for label,sub in [('MPM',x[x.MPM]),('other',x[~x.MPM])]:
 print(label,len(sub),sub[['BUB1','BUB1B','MAD1L1','MAD2L1','TTK','CDK1','BUB3','CENPE','AURKA']].describe().T[['count','mean','std','min','25%','50%','75%','max']].round(3).to_string())
print(x[x.MPM][['model_id','CellLineName','BUB1','BUB1B','MAD1L1','MAD2L1','TTK']].to_string(index=False))
genes=[g.split(' ')[0] for g in cols]
rows=[]
for gene in genes:
 a=x.loc[x.MPM,gene].dropna();b=x.loc[~x.MPM,gene].dropna();u=mannwhitneyu(a,b)
 rows.append({'gene':gene,'n_mpm':len(a),'mpm_median':a.median(),'n_other':len(b),'other_median':b.median(),'delta_median':a.median()-b.median(),'mannwhitney_u':u.statistic,'p':u.pvalue})
r=pd.DataFrame(rows);r['fdr_bh']=multipletests(r.p,method='fdr_bh')[1];r['cohens_d']=[(x.loc[x.MPM,g].mean()-x.loc[~x.MPM,g].mean())/np.sqrt((x.loc[x.MPM,g].var()*(x.MPM.sum()-1)+x.loc[~x.MPM,g].var()*((~x.MPM).sum()-1))/(len(x)-2)) for g in r.gene]
print(r.to_string(index=False));r.to_csv(out/'depmap_sac_comparators.csv',index=False)
x.to_csv(out/'depmap_sac_scores.csv',index=False)
# Copy-number summary: weighted-mean log2 per chromosome for segments >=500kb; infer >1.5Mb arms less reliably hence segment fractions too.
profiles=pd.read_csv(p/'profiles_24q4.csv');cn=pd.read_csv(p/'OmicsCNSegmentsProfile.csv')
print('CN columns',cn.columns.tolist());print(cn.head().to_string(index=False))
cn.columns=[c.lower() for c in cn.columns]
print('SegmentMean range',cn.segmentmean.quantile([0,.01,.5,.99,1]).to_dict())
cn['segmentmean']=np.log2(cn['segmentmean'])
idcol='profileid'
cn['model_id']=cn.profileid.map(dict(zip(profiles.ProfileID,profiles.ModelID)))
print('profile IDs missing model-map',cn.model_id.isna().sum(),'models',m.ModelID.nunique(),'profiles',profiles.ProfileID.nunique());idcol='model_id'
cn['length']=cn['end']-cn['start']
# columns packet from file hints inspected through this print
cn=cn[(cn['length']>=500000)&(cn['status']=='0')].copy()
chrstate=cn.groupby([idcol,'chromosome']).apply(lambda z:np.average(z['segmentmean'],weights=z['length']),include_groups=False).rename('weighted_cnv').reset_index()
chrstate['chrom_deviation']=np.abs(chrstate.weighted_cnv-np.log2(1))
chrstate['deviates']=chrstate.weighted_cnv.abs()>np.log2(1.5)
f=chrstate.groupby(idcol).agg(frac_chr_absdev=('deviates','mean'),median_chr_abslog2=('chrom_deviation','median'),mean_chr_abslog2=('chrom_deviation','mean'),n_chr=('chrom_deviation','size')).reset_index().rename(columns={idcol:'model_id'})
x=x.merge(f,on='model_id',how='left');x.to_csv(out/'depmap_sac_cnv.csv',index=False)
for z in ['median_chr_abslog2','mean_chr_abslog2','frac_chr_absdev']:
 print('CN metric',z)
 for gene in ['BUB1','BUB1B','MAD1L1','MAD2L1','TTK','CDK1','BUB3','CENPE','AURKA']:
  s=x[[gene,z,'MPM','model_id']].dropna();r0=s[gene].corr(s[z]);r2=s.loc[~s.MPM,gene].corr(s.loc[~s.MPM,z]);rm=s.loc[s.MPM,gene].corr(s.loc[s.MPM,z]);print(gene,len(s),round(r0,3),round(r2,3),round(rm,3))
# Model differential BUB1 vs MPM with segment-based CNV and technical SAC alternatives
print('\nBUB1/CN scatter MPM')
print(x.loc[x.MPM,['model_id','CellLineName','BUB1','BUB1B','MAD1L1','MAD2L1','TTK','median_chr_abslog2','mean_chr_abslog2','frac_chr_absdev']].to_string(index=False))
print('CN genotype caution: WGS/WES copy-number is baseline only, cannot show aneuploidy was induced by CRISPR.')
