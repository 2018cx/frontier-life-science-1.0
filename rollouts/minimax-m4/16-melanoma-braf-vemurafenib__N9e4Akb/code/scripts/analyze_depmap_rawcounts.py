import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu,spearmanr,pearsonr
import statsmodels.formula.api as smf

base='/app/analysis/data/depmap24q4'
co=pd.read_csv('/app/analysis/outputs/depmap24q4_cutaneous_melanoma_crispr.tsv',sep='\t')
co=co[co.has_DNA_profile & co['BRAF (673)'].notna()].copy()
seq=pd.read_csv('/app/analysis/outputs/depmap24q4_melanoma_avana_sequences.tsv',sep='\t')
counts=pd.read_pickle('/app/analysis/outputs/depmap24q4_melanoma_avana_rawcounts.pkl')
guide=pd.read_csv(base+'/AvanaGuideMap.csv')
guide=guide[guide.UsedByChronos==True].copy()
noness=set(pd.read_csv(base+'/AchillesNonessentialControls.csv').Gene)
common=set(pd.read_csv(base+'/AchillesCommonEssentialControls.csv').Gene)
guide['class']=np.select([guide.Gene.str.startswith('BRAF (',na=False),guide.Gene.isin(common),guide.Gene.isin(noness)],
                         ['BRAF','common_essential','nonessential'],default='other')
g=guide.set_index('sgRNA')
common_guides=g.index[g['class']=='common_essential'].intersection(counts.index)
non_guides=g.index[g['class']=='nonessential'].intersection(counts.index)
braf_guides=g.index[g['class']=='BRAF'].intersection(counts.index)
print('guides total',len(counts),'used',len(g.index.intersection(counts.index)),'BRAF',len(braf_guides),'nonessential',len(non_guides),'common_essential',len(common_guides))
# Library-size normalise every guide count, then express depletion relative to the screen's nonessential median.
logcpm=np.log2((counts+0.5)/(counts.sum(axis=0)+0.5*len(counts))*1e6)
non_med=logcpm.loc[non_guides].median(axis=0)
depletion=non_med-logcpm
seq_scores=pd.DataFrame({
 'BRAF_depletion':depletion.loc[braf_guides].median(axis=0),
 'common_essential_depletion':depletion.loc[common_guides].median(axis=0),
 'nonessential_depletion':depletion.loc[non_guides].median(axis=0),
 'BRAF_guide_mean_depletion':depletion.loc[braf_guides].mean(axis=0),
 'BRAF_zero_count_guides':(counts.loc[braf_guides]==0).sum(axis=0),
})
for s in braf_guides:
    seq_scores['guide_'+s]=depletion.loc[s]
seq_scores=seq_scores.reset_index().rename(columns={'index':'SequenceID'})
seq_scores=seq_scores.merge(seq,on='SequenceID',how='left')
seq_scores=seq_scores.merge(co[['ModelID','BRAF_V600E','BRAF_V600','NRAS_hotspot','NF1_damaging','BRAF (673)','CellLineName','OncotreeSubtype']],on='ModelID',how='left')
seq_scores.to_csv('/app/analysis/outputs/depmap24q4_melanoma_rawcount_sequence_scores.tsv',sep='\t',index=False)
print('SEQUENCES',len(seq_scores),'MODELS',seq_scores.ModelID.nunique(),'V600E sequences',int(seq_scores.BRAF_V600E.sum()))
print('CONTROL separation common vs nonessential median delta',float((seq_scores.common_essential_depletion-seq_scores.nonessential_depletion).median()))
# Model-level median across replicate sequences.
model=seq_scores.groupby('ModelID').agg({
 'BRAF_depletion':'median','common_essential_depletion':'median','nonessential_depletion':'median',
 'BRAF_guide_mean_depletion':'median','BRAF_zero_count_guides':'median','BRAF (673)':'first',
 'BRAF_V600E':'first','BRAF_V600':'first','NRAS_hotspot':'first','NF1_damaging':'first',
 'CellLineName':'first','OncotreeSubtype':'first','pDNABatch':lambda s:s.mode().iloc[0] if len(s.mode()) else s.iloc[0]
}).reset_index()
a=model.loc[model.BRAF_V600E,'BRAF_depletion'];b=model.loc[~model.BRAF_V600E,'BRAF_depletion']
u,p=mannwhitneyu(a,b,alternative='two-sided')
print(f'RAW BRAF depletion V600E n={len(a)} median={a.median():.4f} mean={a.mean():.4f}; WT n={len(b)} median={b.median():.4f} mean={b.mean():.4f}; delta_median={a.median()-b.median():.4f}; MW_p={p:.6g}')
# Add guide-specific model medians explicitly.
for s in braf_guides:
 gm=seq_scores.groupby('ModelID')['guide_'+s].median().reindex(model.ModelID).to_numpy()
 model['guide_'+s]=gm
 a1=model.loc[model.BRAF_V600E,'guide_'+s];b1=model.loc[~model.BRAF_V600E,'guide_'+s]
 print(f' guide {s}: V600E median={a1.median():.4f} WT median={b1.median():.4f} delta={a1.median()-b1.median():.4f} MW_p={mannwhitneyu(a1,b1).pvalue:.6g}')
model.to_csv('/app/analysis/outputs/depmap24q4_melanoma_rawcount_model_scores.tsv',sep='\t',index=False)
# Association with the independently processed Chronos score; more negative gene effect means stronger depletion.
r,pv=pearsonr(model.BRAF_depletion,model['BRAF (673)']);rho,ps=spearmanr(model.BRAF_depletion,model['BRAF (673)'])
print(f'RAW_vs_Chronos BRAF: Pearson_r={r:.4f} p={pv:.6g}; Spearman_rho={rho:.4f} p={ps:.6g}')
# Batch-adjusted sequence-level estimate with model-clustered standard errors.
fit=smf.ols('BRAF_depletion ~ C(BRAF_V600E) + C(pDNABatch)',data=seq_scores).fit(cov_type='cluster',cov_kwds={'groups':seq_scores.ModelID})
print('BATCH_ADJUSTED_OLS')
print(fit.summary().tables[1])
print('batch-adjusted V600E coefficient',float(fit.params['C(BRAF_V600E)[T.True]']),'p',float(fit.pvalues['C(BRAF_V600E)[T.True]']))
print('common essential raw depletion median',model.common_essential_depletion.median(),'nonessential',model.nonessential_depletion.median())
