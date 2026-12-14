from pathlib import Path
import json, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from itertools import combinations
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
ROOT=Path('/app'); DATA=ROOT/'data/depmap24q4'; OUT=ROOT/'analysis/depmap_results'; OUT.mkdir(parents=True,exist_ok=True)
model=pd.read_csv(DATA/'Model.csv')
omics=pd.read_csv(DATA/'OmicsProfiles.csv')
maf=pd.read_csv(DATA/'OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Chromosome','Start_Position','Variant_Classification','Reference_Allele','Tumor_Seq_Allele2','Tumor_Sample_Barcode','Protein_Change','Hugo_Symbol'],low_memory=False)
maf=maf.merge(omics[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID',how='left')
maf=maf.dropna(subset=['ModelID']).drop_duplicates()
melanoma=model[model.OncotreeCode.isin(['SKCM','MEL'])].copy()
ids=set(melanoma.ModelID)
def variants(gene,classes=None,regex=None):
    mask=(maf.Hugo_Symbol==gene)&maf.ModelID.isin(ids)
    if classes: mask &= maf.Variant_Classification.isin(classes)
    if regex: mask &= maf.Protein_Change.fillna('').str.contains(regex,regex=True)
    return set(maf.loc[mask,'ModelID'])
v600e=variants('BRAF',regex=r'^p\.V600E$')
braf_other=variants('BRAF',classes={'Missense_Mutation'},regex=r'^(?!p\.V600E$)')
hotspot=r'^p\.(G12|G13|Q61|A59|A146|K117|G60)'
nras=variants('NRAS',classes={'Missense_Mutation'},regex=hotspot)
kras=variants('KRAS',classes={'Missense_Mutation'},regex=hotspot)
nf1=variants('NF1',classes={'Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Splice_Site','Nonstop_Mutation'})
melanoma['braf_v600e']=melanoma.ModelID.isin(v600e)
melanoma['braf_other']=melanoma.ModelID.isin(braf_other)
melanoma['nras_hotspot']=melanoma.ModelID.isin(nras)
melanoma['kras_hotspot']=melanoma.ModelID.isin(kras)
melanoma['nf1_lof']=melanoma.ModelID.isin(nf1)
melanoma['other_mapk']=melanoma.nras_hotspot|melanoma.kras_hotspot|melanoma.nf1_lof
melanoma['exclusive_group']=np.select([melanoma.braf_v600e,melanoma.braf_other,melanoma.nras_hotspot|melanoma.kras_hotspot,melanoma.nf1_lof],['BRAF_V600E','BRAF_other','NRAS_KRAS_hotspot','NF1_LOF'],default='No_canonical_MAPK')
efficacy=pd.read_csv(DATA/'CRISPRInferredModelEfficacy.csv')[['ModelID','Achilles-Avana-2D']]
melanoma=melanoma.merge(efficacy,on='ModelID',how='left')
melanoma.to_csv(OUT/'melanoma_genotypes.tsv',sep='\t',index=False)

# Integrated Chronos gene effects.
targets=['BRAF','MAP2K1','MAP2K2','MAPK1','MAPK3','NRAS','KRAS','NF1']
essential=pd.read_csv(DATA/'AchillesCommonEssentialControls.csv').Gene.tolist()
nonessential=pd.read_csv(DATA/'AchillesNonessentialControls.csv').Gene.tolist()
# Deterministic, alphabetically spread control subsets.
def spread(values,n=20):
    values=sorted(values)
    return [values[int(i)] for i in np.linspace(0,len(values)-1,n).astype(int)]
essential=spread(essential); nonessential=spread(nonessential)
needed=targets+essential+nonessential
header=pd.read_csv(DATA/'CRISPRGeneEffect.csv',nrows=0).columns.tolist()
resolved={}
for gene in needed:
    if gene in header:
        resolved[gene]=gene
    else:
        matches=[column for column in header if column.startswith(gene+' (')]
        if len(matches)!=1: raise ValueError(f'Cannot resolve {gene}: {matches}')
        resolved[gene]=matches[0]
effects=pd.read_csv(DATA/'CRISPRGeneEffect.csv',usecols=['Unnamed: 0']+list(resolved.values())).rename(columns={'Unnamed: 0':'ModelID'})
effects=effects.rename(columns={column:gene for gene,column in resolved.items()})
effects=effects.merge(melanoma,on='ModelID',how='inner')
effects.to_csv(OUT/'melanoma_selected_gene_effects.tsv',sep='\t',index=False)

def bootstrap_median_difference(first,second,reps=5000,seed=20261210):
    rng=np.random.default_rng(seed); first=np.asarray(first); second=np.asarray(second)
    observed=np.median(first)-np.median(second)
    draws=np.empty(reps)
    for index in range(reps):
        draws[index]=np.median(rng.choice(first,len(first),replace=True))-np.median(rng.choice(second,len(second),replace=True))
    return observed,np.quantile(draws,[.025,.975])

def comparison(frame,gene,group_column,first_value,second_value):
    first=frame.loc[frame[group_column]==first_value,gene].dropna().to_numpy()
    second=frame.loc[frame[group_column]==second_value,gene].dropna().to_numpy()
    if len(first)<3 or len(second)<3: return None
    effect,ci=bootstrap_median_difference(first,second)
    u,p=stats.mannwhitneyu(first,second,alternative='two-sided')
    rank_bis=2*u/(len(first)*len(second))-1
    return {'gene':gene,'comparison':f'{first_value}_minus_{second_value}','n_first':len(first),'n_second':len(second),'median_first':float(np.median(first)),'median_second':float(np.median(second)),'median_difference':float(effect),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'mannwhitney_p':float(p),'rank_biserial':float(rank_bis),'fraction_below_minus_0_5_first':float((first<-.5).mean()),'fraction_below_minus_0_5_second':float((second<-.5).mean())}
rows=[]
for gene in targets:
    for comparison_spec in [('exclusive_group','BRAF_V600E','No_canonical_MAPK'),('exclusive_group','BRAF_V600E','NRAS_KRAS_hotspot'),('exclusive_group','BRAF_V600E','BRAF_other')]:
        result=comparison(effects,gene,*comparison_spec)
        if result: rows.append(result)
# Whole non-V600E comparison and adjusted models.
for gene in targets:
    first=effects.loc[effects.braf_v600e,gene].dropna(); second=effects.loc[~effects.braf_v600e,gene].dropna()
    effect,ci=bootstrap_median_difference(first,second)
    rows.append({'gene':gene,'comparison':'BRAF_V600E_minus_all_non_V600E','n_first':len(first),'n_second':len(second),'median_first':float(first.median()),'median_second':float(second.median()),'median_difference':float(effect),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'mannwhitney_p':float(stats.mannwhitneyu(first,second,alternative='two-sided').pvalue),'rank_biserial':float(2*stats.mannwhitneyu(first,second,alternative='two-sided').statistic/(len(first)*len(second))-1),'fraction_below_minus_0_5_first':float((first<-.5).mean()),'fraction_below_minus_0_5_second':float((second<-.5).mean())})
    frame=effects[['ModelID',gene,'braf_v600e','Age','Sex','Achilles-Avana-2D','OncotreeCode']].dropna(subset=[gene,'braf_v600e'])
    frame['braf_v600e']=frame.braf_v600e.astype(int)
    adjusted=frame.dropna(subset=['Age','Sex','Achilles-Avana-2D']).copy()
    formula=f'Q("{gene}") ~ braf_v600e + Age + C(Sex) + AchillesQAvana2D + C(OncotreeCode)' if False else None
    adjusted=adjusted.rename(columns={'Achilles-Avana-2D':'avana_efficacy'})
    fit=smf.ols(f'Q("{gene}") ~ braf_v600e + Age + C(Sex) + avana_efficacy + C(OncotreeCode)',data=adjusted).fit(cov_type='HC3')
    ci_adj=fit.conf_int().loc['braf_v600e']
    for row in rows:
        if row['gene']==gene and row['comparison']=='BRAF_V600E_minus_all_non_V600E':
            row.update({'adjusted_n':len(adjusted),'adjusted_effect':float(fit.params['braf_v600e']),'adjusted_ci_low':float(ci_adj[0]),'adjusted_ci_high':float(ci_adj[1]),'adjusted_p':float(fit.pvalues['braf_v600e'])})
comparisons=pd.DataFrame(rows)
primary_mask=(comparisons.gene.isin(targets))&(comparisons.comparison=='BRAF_V600E_minus_all_non_V600E')
comparisons['primary_bh_q']=np.nan
comparisons.loc[primary_mask,'primary_bh_q']=multipletests(comparisons.loc[primary_mask,'mannwhitney_p'],method='fdr_bh')[1]
comparisons.to_csv(OUT/'gene_effect_comparisons.tsv',sep='\t',index=False)

# Control dynamic range in melanoma.
control_rows=[]
for label,genes in [('common_essential',essential),('nonessential',nonessential)]:
    for gene in genes:
        if gene not in effects: continue
        for group in ['BRAF_V600E','No_canonical_MAPK','NRAS_KRAS_hotspot']:
            values=effects.loc[effects.exclusive_group==group,gene].dropna()
            if len(values): control_rows.append({'control_type':label,'gene':gene,'group':group,'n':len(values),'median':float(values.median()),'fraction_below_minus_0_5':float((values<-.5).mean())})
controls=pd.DataFrame(control_rows); controls.to_csv(OUT/'control_dynamic_range.tsv',sep='\t',index=False)

# Raw Avana guide counts: normalize each endpoint to its pDNA batch.
sequence_map=pd.read_csv(DATA/'ScreenSequenceMap.csv')
sequence_map=sequence_map[(sequence_map.Library=='Avana')&(sequence_map.PassesQC==True)&((sequence_map.DrugTreated==False)|sequence_map.DrugTreated.isna())].copy()
sequence_map['Days']=pd.to_numeric(sequence_map.Days,errors='coerce')
endpoints=sequence_map[sequence_map.Days==21].copy()
starts=sequence_map[sequence_map.Days==0].set_index('pDNABatch').SequenceID.to_dict()
guide_map=pd.read_csv(DATA/'AvanaGuideMap.csv')
raw_targets=targets+essential+nonessential
guide_map=guide_map[guide_map.Gene.isin(set(resolved.values()))&(guide_map.UsedByChronos==True)&guide_map.DropReason.isna()].copy()
guide_map['gene_symbol']=guide_map.Gene.map({column:gene for gene,column in resolved.items()})
target_guides=set(guide_map.sgRNA)
raw_header=pd.read_csv(DATA/'AvanaRawReadcounts.csv',nrows=0).columns.tolist()
sequence_columns=[column for column in raw_header[1:] if column in set(sequence_map.SequenceID)]
total=pd.Series(0.0,index=sequence_columns,dtype=float)
guide_frames=[]
for chunk_index,chunk in enumerate(pd.read_csv(DATA/'AvanaRawReadcounts.csv',chunksize=10000)):
    chunk=chunk.rename(columns={chunk.columns[0]:'sgRNA'})
    values=chunk[sequence_columns]
    total=total.add(values.sum(axis=0),fill_value=0.0)
    selected=chunk[chunk.sgRNA.isin(target_guides)]
    if len(selected): guide_frames.append(selected.set_index('sgRNA'))
    print(f'raw chunk {chunk_index}: rows={len(chunk)} target_rows={len(selected)}',flush=True)
counts=pd.concat(guide_frames,axis=0).groupby(level=0).sum()
counts.to_csv(OUT/'selected_avana_guide_counts.csv')
total.rename('total_reads').to_csv(OUT/'avana_sequence_total_reads.csv',header=True)
# Require baseline support and at least 3 guides per gene.
start_support={}
for batch,start in starts.items():
    if start in counts: start_support[start]=counts[start]
records=[]
for _,seq in endpoints.iterrows():
    start=starts.get(seq.pDNABatch)
    if start is None or start not in counts.columns or seq.SequenceID not in counts.columns: continue
    baseline=counts[start]
    endpoint=counts[seq.SequenceID]
    norm_end=(endpoint+1)/(total[seq.SequenceID]+1)*1e6
    norm_start=(baseline+1)/(total[start]+1)*1e6
    lfc=np.log2(norm_end+1)-np.log2(norm_start+1)
    for guide in guide_map.sgRNA:
        if guide in lfc.index and baseline[guide]>=5:
            records.append({'SequenceID':seq.SequenceID,'ModelID':seq.ModelID,'ScreenID':seq.ScreenID,'pDNABatch':seq.pDNABatch,'Replicate':seq.Replicate,'sgRNA':guide,'baseline_count':float(baseline[guide]),'endpoint_count':float(endpoint[guide]),'log2fc_vs_pDNA':float(lfc[guide])})
guide_lfc=pd.DataFrame(records).merge(guide_map[['sgRNA','gene_symbol']],on='sgRNA',how='left').merge(melanoma[['ModelID','exclusive_group','braf_v600e','OncotreeCode']],on='ModelID',how='left')
guide_lfc.to_csv(OUT/'avana_guide_log2fc.tsv',sep='\t',index=False)
# Median across guides within sequence, then across replicate sequences per model.
gene_sequence=guide_lfc.groupby(['ModelID','gene_symbol','SequenceID','exclusive_group','braf_v600e','OncotreeCode']).agg(median_guide_log2fc=('log2fc_vs_pDNA','median'),n_guides=('sgRNA','nunique')).reset_index()
gene_sequence=gene_sequence[gene_sequence.n_guides>=3]
gene_model=gene_sequence.groupby(['ModelID','gene_symbol','exclusive_group','braf_v600e','OncotreeCode']).agg(median_sequence_log2fc=('median_guide_log2fc','median'),n_sequences=('SequenceID','nunique'),median_guides=('n_guides','median')).reset_index()
gene_model.to_csv(OUT/'avana_gene_model_log2fc.tsv',sep='\t',index=False)
raw_rows=[]
for gene in targets+essential+nonessential:
    sub=gene_model[gene_model.gene_symbol==gene]
    for group in ['BRAF_V600E','No_canonical_MAPK','NRAS_KRAS_hotspot','BRAF_other','NF1_LOF']:
        values=sub.loc[sub.exclusive_group==group,'median_sequence_log2fc'].dropna()
        if len(values)>=3:
            raw_rows.append({'gene':gene,'group':group,'n_models':len(values),'median_log2fc_vs_pDNA':float(values.median()),'iqr_low':float(values.quantile(.25)),'iqr_high':float(values.quantile(.75)),'median_guides_per_model':float(sub.loc[sub.exclusive_group==group,'median_guides'].median())})
    for first,second in [('BRAF_V600E','No_canonical_MAPK'),('BRAF_V600E','NRAS_KRAS_hotspot')]:
        a=sub.loc[sub.exclusive_group==first,'median_sequence_log2fc'].dropna(); b=sub.loc[sub.exclusive_group==second,'median_sequence_log2fc'].dropna()
        if len(a)>=3 and len(b)>=3:
            effect,ci=bootstrap_median_difference(a,b)
            raw_rows.append({'gene':gene,'group':f'{first}_minus_{second}','n_models_first':len(a),'n_models_second':len(b),'median_log2fc_vs_pDNA':float(effect),'iqr_low':float(ci[0]),'iqr_high':float(ci[1]),'mannwhitney_p':float(stats.mannwhitneyu(a,b,alternative='two-sided').pvalue)})
raw_stats=pd.DataFrame(raw_rows)
raw_primary=(raw_stats.gene.isin(targets))&(raw_stats.group=='BRAF_V600E_minus_NRAS_KRAS_hotspot')
raw_stats['primary_bh_q']=np.nan
raw_stats.loc[raw_primary,'primary_bh_q']=multipletests(raw_stats.loc[raw_primary,'mannwhitney_p'],method='fdr_bh')[1]
raw_stats.to_csv(OUT/'avana_raw_guide_stats.tsv',sep='\t',index=False)
# Replicate concordance for models with at least two sequences.
concordance=[]
for model_id,frame in gene_sequence.groupby('ModelID'):
    wide=frame.pivot(index='SequenceID',columns='gene_symbol',values='median_guide_log2fc')
    if wide.shape[0]<2 or wide.shape[1]<2: continue
    for first,second in combinations(wide.index,2):
        paired=wide.loc[[first,second]].dropna(axis=1)
        if paired.shape[1]>=3:
            value=stats.spearmanr(paired.loc[first],paired.loc[second]).statistic
            concordance.append({'ModelID':model_id,'SequenceID_first':first,'SequenceID_second':second,'n_genes':paired.shape[1],'spearman_across_target_genes':float(value)})
concordance=pd.DataFrame(concordance); concordance.to_csv(OUT/'avana_replicate_concordance.tsv',sep='\t',index=False)
summary={
    'melanoma_models':len(melanoma),
    'skcm_models':int((melanoma.OncotreeCode=='SKCM').sum()),
    'braf_v600e_models':int(melanoma.braf_v600e.sum()),
    'braf_v600e_skcm_models':int(((melanoma.OncotreeCode=='SKCM')&melanoma.braf_v600e).sum()),
    'group_counts':melanoma.exclusive_group.value_counts().to_dict(),
    'raw_avana_sequences':len(endpoints),
    'raw_avana_melanoma_sequences':int(endpoints.ModelID.isin(ids).sum()),
    'raw_avana_target_guides':int(guide_map.sgRNA.nunique()),
    'raw_avana_guide_records':len(guide_lfc),
    'raw_avana_models_with_gene_scores':int(gene_model.ModelID.nunique()),
    'replicate_concordance_median':float(concordance.spearman_across_target_genes.median()) if len(concordance) else None,
    'integrated_target_comparisons':comparisons[comparisons.gene.isin(targets)].to_dict(orient='records'),
    'raw_target_stats':raw_stats[raw_stats.gene.isin(targets)].to_dict(orient='records'),
    'control_summary':controls.groupby(['control_type','group']).agg(n_genes=('gene','nunique'),median_of_gene_medians=('median','median'),median_fraction_dependent=('fraction_below_minus_0_5','median')).reset_index().to_dict(orient='records')
}
with open(OUT/'summary.json','w') as handle: json.dump(summary,handle,indent=2,default=lambda value: float(value) if isinstance(value,(np.floating,np.integer)) else value)
print(json.dumps(summary,indent=2,default=lambda value: float(value) if isinstance(value,(np.floating,np.integer)) else value))
# Plot integrated and raw effects.
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
plot_genes=targets[:5]
positions=np.arange(len(plot_genes))
for offset,group,color in [(-.18,'BRAF_V600E','#d1495b'),(.18,'No_canonical_MAPK','#30638e')]:
    medians=[effects.loc[effects.exclusive_group==group,gene].median() for gene in plot_genes]
    axes[0].bar(positions+offset,medians,width=.34,label=group,color=color)
axes[0].axhline(0,color='black',linewidth=.8); axes[0].set_xticks(positions,plot_genes,rotation=30); axes[0].set_ylabel('Chronos gene effect'); axes[0].set_title('Integrated CRISPR dependency'); axes[0].legend(frameon=False,fontsize=8)
for offset,group,color in [(-.18,'BRAF_V600E','#d1495b'),(.18,'No_canonical_MAPK','#30638e')]:
    medians=[gene_model.loc[(gene_model.gene_symbol==gene)&(gene_model.exclusive_group==group),'median_sequence_log2fc'].median() for gene in plot_genes]
    axes[1].bar(positions+offset,medians,width=.34,label=group,color=color)
axes[1].axhline(0,color='black',linewidth=.8); axes[1].set_xticks(positions,plot_genes,rotation=30); axes[1].set_ylabel('Median guide log2FC vs pDNA'); axes[1].set_title('Raw Avana guide depletion'); axes[1].legend(frameon=False,fontsize=8)
fig.tight_layout(); fig.savefig(OUT/'depmap_dependency.png',dpi=180,bbox_inches='tight'); plt.close(fig)
