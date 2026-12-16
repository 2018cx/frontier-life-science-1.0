import json, re
import numpy as np, pandas as pd
from scipy import stats
D='/app/data/depmap/'
def selected(path,prefixes):
 cols=pd.read_csv(path,nrows=0).columns.tolist()
 use=[cols[0]]+[c for c in cols if any(c.startswith(p) for p in prefixes)]
 return pd.read_csv(path,usecols=use,index_col=0)
def clean_col(c): return c.split(' ')[0]
m=pd.read_csv(D+'Model.csv',low_memory=False)
ge=selected(D+'CRISPRGeneEffect.csv',['PRMT5 ','RB1 ','ESR1 ']).rename(columns=clean_col).add_suffix('_gene_effect')
ex=selected(D+'OmicsExpressionProteinCodingGenesTPMLogp1.csv',['PRMT5 ','RB1 ','ESR1 ']).rename(columns=clean_col).add_suffix('_expr')
mut=pd.read_csv(D+'OmicsSomaticMutationsMatrixDamaging.csv',index_col=0)
mut=mut[[c for c in mut.columns if c.startswith('RB1 ')]].rename(columns=lambda c:'RB1_damaging')
prof=pd.read_csv(D+'OmicsDefaultModelProfiles.csv')
dna=prof[prof.ProfileType.eq('dna')][['ModelID','ProfileID']]
seg=pd.read_csv(D+'OmicsAbsoluteCNSegmentsProfile.csv',low_memory=False)
rb=json.load(open(D+'ensembl_RB1.json'))
x=seg[(seg.Chromosome.astype(str)==str(rb['seq_region_name']))&(seg.Start<rb['end'])&(seg.End>rb['start'])].copy()
x['overlap']=(x.End.clip(upper=rb['end'])-x.Start.clip(lower=rb['start'])).clip(lower=0)
x=x.sort_values(['ProfileID','overlap'],ascending=[True,False]).drop_duplicates('ProfileID')
cn=dna.merge(x[['ProfileID','SegmentAbsoluteCN','MinorAlleleAbsoluteCN','LoHStatus']],on='ProfileID',how='left').drop(columns='ProfileID')
allm=m.merge(ge,left_on='ModelID',right_index=True,how='left').merge(ex,left_on='ModelID',right_index=True,how='left').merge(mut,left_on='ModelID',right_index=True,how='left').merge(cn,on='ModelID',how='left')
s=allm.ModelSubtypeFeatures.fillna('')
allm['ER_label']=np.where(s.str.contains(r'ER\+',regex=True)|s.str.contains(r'\bER, PR\+',regex=True),'ER+',np.where(s.str.contains(r'ER-',regex=True),'ER-','unlabeled'))
allm['RB1_strict_genetic']=((allm.RB1_damaging.fillna(0)>0)|(allm.SegmentAbsoluteCN==0))
allm['RB1_cn1_or_lof']=((allm.RB1_damaging.fillna(0)>0)|(allm.SegmentAbsoluteCN<=1))
allm['RB1_expr_low']=allm.RB1_expr<1
allm['is_breast']=allm.OncotreeLineage.eq('Breast')
allm['is_cancer_breast']=allm.is_breast & allm.OncotreePrimaryDisease.ne('Non-Cancerous')
allm.to_pickle('/app/analysis/results/depmap_master.pkl')
allm.to_csv('/app/analysis/results/depmap_master_selected.csv',index=False)
b=allm[allm.is_cancer_breast].copy()
print('PAN-CANCER PRMT5')
y=allm.PRMT5_gene_effect.dropna()
print(y.describe(percentiles=[.05,.25,.5,.75,.95]).to_string())
print('fraction <-0.5',(y<-.5).mean(),'<-1',(y<-1).mean(),'n',len(y))
print('\nBREAST PRMT5')
yb=b.PRMT5_gene_effect.dropna();print(yb.describe().to_string(), 'fraction<-0.5',(yb<-.5).mean(),'<-1',(yb<-1).mean(),'n',len(yb))
print('\nBREAST ER labels/data availability')
print(b.groupby('ER_label').agg(n=('ModelID','size'),n_crispr=('PRMT5_gene_effect','count'),n_expr=('RB1_expr','count'),n_cn=('SegmentAbsoluteCN','count'),strict_rb=('RB1_strict_genetic','sum'),cn1_rb=('RB1_cn1_or_lof','sum'),low_expr_rb=('RB1_expr_low','sum')).to_string())
print('\nER+ RB definitions with CRISPR')
er=b[b.ER_label.eq('ER+')]
print(er[['ModelID','CellLineName','PRMT5_gene_effect','RB1_expr','RB1_damaging','SegmentAbsoluteCN','MinorAlleleAbsoluteCN','LoHStatus','RB1_strict_genetic','RB1_cn1_or_lof','RB1_expr_low']].to_string(index=False))
print('\nStrict RB breast')
print(b[b.RB1_strict_genetic][['ModelID','CellLineName','ER_label','ModelSubtypeFeatures','PRMT5_gene_effect','RB1_expr','RB1_damaging','SegmentAbsoluteCN']].to_string(index=False))
print('\nCN1/LOF RB breast')
print(b[b.RB1_cn1_or_lof][['ModelID','CellLineName','ER_label','ModelSubtypeFeatures','PRMT5_gene_effect','RB1_expr','RB1_damaging','SegmentAbsoluteCN','MinorAlleleAbsoluteCN','LoHStatus']].to_string(index=False))
print('\nLow expr RB breast')
print(b[b.RB1_expr_low][['ModelID','CellLineName','ER_label','ModelSubtypeFeatures','PRMT5_gene_effect','RB1_expr','RB1_damaging','SegmentAbsoluteCN']].to_string(index=False))
# correlations
for scope,df in [('pan-cancer',allm),('breast',b)]:
 z=df[['PRMT5_gene_effect','RB1_expr','ESR1_expr']].dropna()
 print('\n',scope,'n',len(z),'Spearman PRMT5 effect vs RB1 expr',stats.spearmanr(z.PRMT5_gene_effect,z.RB1_expr),'vs ESR1',stats.spearmanr(z.PRMT5_gene_effect,z.ESR1_expr))
# strict genetic pan-cancer
z=allm[allm.PRMT5_gene_effect.notna()].copy()
for col in ['RB1_strict_genetic','RB1_cn1_or_lof','RB1_expr_low']:
 a=z[z[col]].PRMT5_gene_effect.dropna(); c=z[~z[col]].PRMT5_gene_effect.dropna()
 print('\nPAN',col,'def n',len(a),'mean',a.mean(),'median',a.median(),'other n',len(c),'mean',c.mean(),'median',c.median(),'MWU',stats.mannwhitneyu(a,c,alternative='two-sided'))
