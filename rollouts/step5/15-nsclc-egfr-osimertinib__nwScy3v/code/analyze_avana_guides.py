from pathlib import Path
import pandas as pd, numpy as np, json
from scipy import stats
P=Path('/app/data/raw/depmap24q4');O=Path('/app/analysis/tables')
cohort=pd.read_csv(O/'depmap24q4_luad_cohort.csv',index_col=0)
guides=pd.read_csv(P/'AvanaGuideMap.csv')
egfr_guides=guides.loc[guides.Gene.str.startswith('EGFR ',na=False)&guides.UsedByChronos.fillna(False),'sgRNA'].tolist()
seqmap=pd.read_csv(P/'ScreenSequenceMap.csv')
seqmap=seqmap[(seqmap.Library=='Avana')&seqmap.PassesQC.fillna(False)&~seqmap.ExcludeFromCRISPRCombined.fillna(False)&~seqmap.DrugTreated.fillna(False)&seqmap.ModelID.isin(cohort.index)]
seq_to_model=dict(zip(seqmap.SequenceID,seqmap.ModelID));seqcols=[c for c in seqmap.SequenceID if c in pd.read_csv(P/'AvanaLogfoldChange.csv',nrows=0).columns]
print('models',seqmap.ModelID.nunique(),'sequences',len(seqcols),'EGFR guides',egfr_guides,flush=True)
lfc_rows=[];count_rows=[];total_reads={c:0 for c in seqcols};nrows=0
for chunk in pd.read_csv(P/'AvanaLogfoldChange.csv',usecols=['Unnamed: 0']+seqcols,chunksize=100000):
    nrows+=len(chunk);s=chunk['Unnamed: 0'];total_reads_col=None
    z=chunk[s.isin(egfr_guides)].copy();z['sgRNA']=z['Unnamed: 0']
    for c in seqcols:
        vals=z[c].to_numpy(dtype=float)
        for guide,val in zip(z.sgRNA,vals):
            if np.isfinite(val):lfc_rows.append({'ModelID':seq_to_model[c],'SequenceID':c,'sgRNA':guide,'LFC':val})
    if nrows%500000==0:print('lfc rows scanned',nrows,flush=True)
lfc=pd.DataFrame(lfc_rows)
# Raw counts: sum all guides per sequence and retain EGFR-guide counts.
for chunk in pd.read_csv(P/'AvanaRawReadcounts.csv',usecols=['Unnamed: 0']+seqcols,chunksize=100000):
    for c in seqcols:total_reads[c]+=float(chunk[c].sum())
    z=chunk[chunk['Unnamed: 0'].isin(egfr_guides)].copy();z['sgRNA']=z['Unnamed: 0']
    for c in seqcols:
        for guide,val in zip(z.sgRNA,z[c]):
            if np.isfinite(val):count_rows.append({'ModelID':seq_to_model[c],'SequenceID':c,'sgRNA':guide,'raw_count':val})
counts=pd.DataFrame(count_rows)
lfc.to_csv(O/'avana_egfr_guide_lfc_long.csv',index=False);counts.to_csv(O/'avana_egfr_guide_counts_long.csv',index=False)
seq_qc=pd.DataFrame([{'ModelID':seq_to_model[c],'SequenceID':c,'total_raw_reads':total_reads[c]} for c in seqcols])
seq_qc.to_csv(O/'avana_sequence_read_qc.csv',index=False)
# Per-guide and per-model summaries.
guide_summary=lfc.groupby(['ModelID','sgRNA']).LFC.agg(['median','mean','std','count']).reset_index()
guide_summary.to_csv(O/'avana_egfr_guide_summary.csv',index=False)
rows=[]
for mid,g in lfc.groupby('ModelID'):
    cg=counts[counts.ModelID==mid]
    q=seq_qc[seq_qc.ModelID==mid]
    gs=guide_summary[guide_summary.ModelID==mid]
    rows.append({'ModelID':mid,'n_sequences':g.SequenceID.nunique(),'n_guide_sequence_obs':len(g),
                 'median_EGFR_guide_LFC':float(g.LFC.median()),'mean_EGFR_guide_LFC':float(g.LFC.mean()),
                 'median_of_guide_medians':float(gs['median'].median()),
                 'n_guides_median_LFC_le_minus_0_5':int((gs['median']<=-.5).sum()),'n_guides':len(gs),
                 'mean_EGFR_guide_raw_count':float(cg.raw_count.mean()),'median_EGFR_guide_raw_count':float(cg.raw_count.median()),
                 'median_sequence_total_reads':float(q.total_raw_reads.median())})
summ=pd.DataFrame(rows).set_index('ModelID').join(cohort[['CellLineName','group','classic_mut','primary_WT','EGFR_effect','EGFR_CN']])
unc=pd.read_csv(P/'CRISPRGeneEffectUncorrected.csv',usecols=['Unnamed: 0','EGFR (1956)']).rename(columns={'Unnamed: 0':'ModelID','EGFR (1956)':'EGFR_effect_uncorrected'}).set_index('ModelID')
summ=summ.join(unc)
summ.to_csv(O/'avana_egfr_model_summary.csv')
print(summ.sort_values('median_EGFR_guide_LFC').to_string(),flush=True)
# Group comparison and correlations.
comp=[]
for g in ['ex19del','L858R','no_detected_EGFR_variant','other_EGFR_variant','no_EGFR_variant_CN_amp']:
    z=summ[summ.group==g]
    if len(z):comp.append({'group':g,'n':len(z),'median_guide_LFC':float(z.median_EGFR_guide_LFC.median()),'median_uncorrected_effect':float(z.EGFR_effect_uncorrected.median()),'n_guide_median_le_minus_0_5':int((z.median_EGFR_guide_LFC<=-.5).sum())})
pd.DataFrame(comp).to_csv(O/'avana_egfr_group_stats.csv',index=False)
valid=summ.dropna(subset=['median_EGFR_guide_LFC','EGFR_effect'])
corr={'n':len(valid),'spearman_guide_vs_chronos':float(stats.spearmanr(valid.median_EGFR_guide_LFC,valid.EGFR_effect).statistic),'spearman_guide_vs_uncorrected':float(stats.spearmanr(valid.median_EGFR_guide_LFC,valid.EGFR_effect_uncorrected).statistic),'pearson_guide_vs_chronos':float(stats.pearsonr(valid.median_EGFR_guide_LFC,valid.EGFR_effect).statistic)}
json.dump(corr,open(O/'avana_egfr_correlations.json','w'),indent=2)
print(json.dumps(corr,indent=2))
