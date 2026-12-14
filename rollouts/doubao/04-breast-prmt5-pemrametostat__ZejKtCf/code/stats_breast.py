import pandas as pd, numpy as np, json
from scipy import stats
D='/app/data/depmap'
eff24=pd.read_csv(f'{D}/CRISPRGeneEffect_24q4.csv', index_col=0)
dep24=pd.read_csv(f'{D}/CRISPRGeneDependency_24q4.csv', index_col=0)
eff21=pd.read_csv(f'{D}/Achilles_gene_effect_21q4.csv', index_col=0)
dep21=pd.read_csv(f'{D}/Achilles_gene_dependency_21q4.csv', index_col=0)
br=pd.read_csv('inputs/breast_master.csv')
br['ER_pos']=br['ESR1']>=8
br.loc[br['ESR1'].isna() & (br['subtype']=='luminal'),'ER_pos']=True
print('breast lines:',len(br),'| in 24Q4:',br['DepMapID'].isin(eff24.index).sum(),'| in 21Q4:',br['DepMapID'].isin(eff21.index).sum())
print('ER+:',br['ER_pos'].sum(),'RB1 strict loss:',br['rb1_loss_strict'].sum(),'inclusive:',br['rb1_loss_inclusive'].sum())

def col(df,g): return df.columns[df.columns.str.startswith(g+' ')]
prmt5_24=col(eff24,'PRMT5')[0]; prmt5_21=col(eff21,'PRMT5')[0]
br=br.set_index('DepMapID')
br['prmt5_chronos']=eff24[prmt5_24].reindex(br.index)
br['prmt5_dep24']=dep24[col(dep24,'PRMT5')[0]].reindex(br.index)
br['prmt5_ceres']=eff21[prmt5_21].reindex(br.index)
br['prmt5_dep21']=dep21[col(dep21,'PRMT5')[0]].reindex(br.index)
br=br.reset_index()
br.to_csv('outputs/breast_with_prmt5.csv',index=False)

print('\n=== PRMT5 gene effect by group (Chronos 24Q4; more negative = stronger dependency) ===')
g=br.dropna(subset=['prmt5_chronos']).groupby(['ER_pos','rb1_loss_strict'])['prmt5_chronos']
print(g.agg(['count','mean','median','std']).round(3))

print('\n=== MDA-MB-134VI (ER+ RB1-deepdel) ===')
print(br.loc[br['sampleId']=='MDAMB134VI_BREAST',['sampleId','prmt5_chronos','prmt5_dep24','prmt5_ceres','prmt5_dep21','ESR1']].to_string(index=False))

def mw(a,b,label):
    u,p=stats.mannwhitneyu(a,b,alternative='two-sided')
    t,pt=stats.ttest_ind(a,b,equal_var=False)
    pooled=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
    d=(a.mean()-b.mean())/pooled
    print(f'{label}: n={len(a)}/{len(b)} means {a.mean():.3f} vs {b.mean():.3f} | MW p={p:.4f} | Welch p={pt:.4f} | Cohen d={d:.2f}')
print('\n=== Contrasts (Chronos) ===')
d=br.dropna(subset=['prmt5_chronos'])
mw(d.loc[d.rb1_loss_strict,'prmt5_chronos'], d.loc[~d.rb1_loss_strict,'prmt5_chronos'],'RB1 loss vs WT (all breast)      ')
mw(d.loc[d.ER_pos,'prmt5_chronos'], d.loc[~d.ER_pos,'prmt5_chronos'],'ER+ vs ER- (all breast)          ')
# inclusive sensitivity
mw(d.loc[d.rb1_loss_inclusive,'prmt5_chronos'], d.loc[~d.rb1_loss_inclusive,'prmt5_chronos'],'RB1 incl-loss vs WT (breast)     ')
# within ER- only (where most RB1 losses live)
erneg=d[~d.ER_pos]
mw(erneg.loc[erneg.rb1_loss_strict,'prmt5_chronos'], erneg.loc[~erneg.rb1_loss_strict,'prmt5_chronos'],'RB1 loss vs WT (ER- breast only) ')

print('\n=== replication: CERES 21Q4 same contrasts ===')
d21=br.dropna(subset=['prmt5_ceres'])
mw(d21.loc[d21.rb1_loss_strict,'prmt5_ceres'], d21.loc[~d21.rb1_loss_strict,'prmt5_ceres'],'RB1 loss vs WT (all breast,CERES)')
mw(d21.loc[d21.ER_pos,'prmt5_ceres'], d21.loc[~d21.ER_pos,'prmt5_ceres'],'ER+ vs ER- (all breast, CERES)   ')
print('\nMDA-MB-134VI percentile within ER+ breast (Chronos):')
erp=d[d.ER_pos]
print(' rank', (erp['prmt5_chronos']<=erp.loc[erp.sampleId=="MDAMB134VI_BREAST",'prmt5_chronos'].iloc[0]).sum(),'of',len(erp))
