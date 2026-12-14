import json,pathlib
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT=pathlib.Path('/app/analysis');RES=ROOT/'results';GENOME=ROOT/'raw/genome'
runs={'plasmid':'SRR12682936','preinfection':'SRR12682937','MOI_0.01':'SRR12682938','MOI_0.3':'SRR12682939'}
counts={};totals={}
for sample,run in runs.items():
    path=RES/f'{run}_guide_counts.tsv'
    df=pd.read_csv(path,sep='\t',header=None,names=['guide','count'])
    counts[sample]=dict(zip(df['guide'],df['count']))
    totals[sample]=int(df['count'].sum())

genes=['AAK1','ACE2','CTSL','GAK','BMP2K','TMEM41B']
gene_guides={}
for gene in genes:
    table=pd.read_csv(GENOME/f'{gene}_candidate_guides.tsv',sep='\t')
    gene_guides[gene]=table.set_index('guide').to_dict('index')

all_rows=[];summaries=[]
background=[]
for gene in genes:
    rows=[]
    for guide,annotation in gene_guides[gene].items():
        values={sample:int(counts[sample].get(guide,0)) for sample in runs}
        if values['plasmid']==0:continue
        cpm={sample:values[sample]/totals[sample]*1e6 for sample in runs}
        row={'gene':gene,'guide':guide,**annotation,**{f'{s}_count':v for s,v in values.items()},**{f'{s}_CPM':v for s,v in cpm.items()}}
        for infected in ['MOI_0.01','MOI_0.3']:
            row[f'{infected}_vs_pre_log2FC']=float(np.log2((cpm[infected]+0.1)/(cpm['preinfection']+0.1)))
            row[f'{infected}_vs_plasmid_log2FC']=float(np.log2((cpm[infected]+0.1)/(cpm['plasmid']+0.1)))
        row['pre_vs_plasmid_log2FC']=float(np.log2((cpm['preinfection']+0.1)/(cpm['plasmid']+0.1)))
        rows.append(row)
    gene_df=pd.DataFrame(rows)
    all_rows.extend(rows)
    evaluable=gene_df[(gene_df['plasmid_CPM']>=1)&(gene_df['preinfection_CPM']>=1)]
    summary={'gene':gene,'n_library_guides':int(len(gene_df)),'n_evaluable_guides':int(len(evaluable)),
             'plasmid_total_counts':int(gene_df['plasmid_count'].sum()) if len(gene_df) else 0,
             'preinfection_total_counts':int(gene_df['preinfection_count'].sum()) if len(gene_df) else 0,
             'median_pre_vs_plasmid_log2FC':float(gene_df['pre_vs_plasmid_log2FC'].median()) if len(gene_df) else None}
    for infected in ['MOI_0.01','MOI_0.3']:
        col=f'{infected}_vs_pre_log2FC'
        summary[f'{infected}_median_log2FC_vs_pre']=float(evaluable[col].median()) if len(evaluable) else None
        summary[f'{infected}_fraction_guides_log2FC_below_minus1']=float((evaluable[col]<-1).mean()) if len(evaluable) else None
        summary[f'{infected}_median_log2FC_vs_plasmid']=float(evaluable[f'{infected}_vs_plasmid_log2FC'].median()) if len(evaluable) else None
    summaries.append(summary)

all_df=pd.DataFrame(all_rows)
all_df.to_csv(RES/'crispr_panel_guide_metrics.csv',index=False)
summary_df=pd.DataFrame(summaries)
summary_df.to_csv(RES/'crispr_gene_summary.csv',index=False)

# Library-background comparison is descriptive, not a neutral-guide claim.
panel_guides=set(all_df['guide'])
background_guides=[guide for guide in counts['plasmid'] if guide not in panel_guides and counts['plasmid'][guide]>=5]
for infected in ['MOI_0.01','MOI_0.3']:
    vals=[]
    for guide in background_guides:
        pre=counts['preinfection'].get(guide,0)/totals['preinfection']*1e6
        inf=counts[infected].get(guide,0)/totals[infected]*1e6
        if pre>=1:vals.append(np.log2((inf+0.1)/(pre+0.1)))
    aak1_vals=all_df.loc[(all_df['gene']=='AAK1')&(all_df['plasmid_CPM']>=1)&(all_df['preinfection_CPM']>=1),f'{infected}_vs_pre_log2FC'].dropna().to_numpy()
    if len(vals) and len(aak1_vals):
        try:p_value=float(mannwhitneyu(aak1_vals,vals,alternative='two-sided').pvalue)
        except Exception:p_value=None
        background.append({'comparison':infected,'n_background_guides':len(vals),'background_median_log2FC':float(np.median(vals)),
                           'AAK1_guide_median_percentile':float((np.array(vals)<=np.median(aak1_vals)).mean()*100),
                           'AAK1_vs_background_MannWhitney_p_descriptive':p_value})

result={'runs':runs,'parsed_guide_read_totals':totals,'gene_summary':summaries,'background_comparisons':background}
(RES/'crispr_screen_analysis.json').write_text(json.dumps(result,indent=2)+'\n')
print('Parsed guide-read totals:',json.dumps(totals,indent=2))
print(summary_df.to_string(index=False))
print('Background comparisons:',json.dumps(background,indent=2))
