from pathlib import Path
import json, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
ROOT=Path('/app'); OUT=ROOT/'analysis/microarray_results'; OUT.mkdir(parents=True,exist_ok=True)
signature=['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5','CCND1','MYC','PHLDA1','ERRFI1','TFAP2A']
housekeeping=['ACTB','GAPDH','HPRT1','TBP']

def read_mapping(platform):
    filename=ROOT/'analysis'/f'{platform}_full_biomart.tsv'
    if not filename.exists():
        filename=ROOT/'analysis'/f'{platform}_signature_biomart.tsv'
    mapping=pd.read_csv(filename,sep='\t',header=None,names=['probe','gene'])
    mapping['probe']=mapping.probe.astype(str).str.replace(r'\.0$', '', regex=True)
    mapping=mapping[mapping.gene.notna()&mapping.probe.ne('nan')&mapping.probe.ne('')&~mapping.probe.str.startswith('AFFX-')&~mapping.probe.str.startswith('AFFX')]
    return mapping.drop_duplicates()

def load_dataset(accession,platform,already_log2=True):
    folder=ROOT/'data'/accession
    sdrf=pd.read_csv(folder/f'{accession}.sdrf.txt',sep='\t')
    sdrf['sample']=sdrf['Source Name'].str.split().str[0]
    frames=[]
    for _,row in sdrf.iterrows():
        filename=folder/f"{row['sample']}_sample_table.txt"
        frame=pd.read_csv(filename,sep='\t').rename(columns={'ID_REF':'probe','VALUE':'value'})
        frame['sample']=row['sample']; frames.append(frame)
    long=pd.concat(frames,ignore_index=True)
    if not already_log2:
        long['value']=np.log2(long['value'].clip(lower=1))
    matrix=long.pivot_table(index='probe',columns='sample',values='value',aggfunc='mean')
    matrix.index=matrix.index.astype(str).str.replace(r'\.0$', '', regex=True)
    mapping=read_mapping(platform)
    mapped=matrix.merge(mapping,left_index=True,right_on='probe',how='inner')
    gene_matrix=mapped.groupby('gene')[sdrf['sample'].tolist()].mean()
    return sdrf,matrix,gene_matrix,mapping

def paired_effects(sdrf,gene_matrix,control_pattern,treatment_pattern,pair_labels=None):
    samples=sdrf['sample'].tolist()
    controls=[sample for sample in samples if re.search(control_pattern,sample)]
    treatments=[sample for sample in samples if re.search(treatment_pattern,sample)]
    if pair_labels is None:
        control_mean=gene_matrix[controls].mean(axis=1)
        treatment_mean=gene_matrix[treatments].mean(axis=1)
        effect=treatment_mean-control_mean
        tstat,pvalue=stats.ttest_ind(gene_matrix[treatments],gene_matrix[controls],axis=1,equal_var=False)
        return effect,pvalue,controls,treatments,None
    effects=[]; pairs=[]
    for label in pair_labels:
        control=[sample for sample in controls if label in sample]
        treatment=[sample for sample in treatments if label in sample]
        if len(control)==1 and len(treatment)==1:
            effects.append(gene_matrix[treatment[0]]-gene_matrix[control[0]]); pairs.append((control[0],treatment[0],label))
    effect_matrix=pd.concat(effects,axis=1)
    effect=effect_matrix.mean(axis=1)
    if effect_matrix.shape[1]>=2:
        tstat,pvalue=stats.ttest_rel(gene_matrix[[pair[1] for pair in pairs]],gene_matrix[[pair[0] for pair in pairs]],axis=1)
    else:
        pvalue=pd.Series(np.nan,index=effect.index)
    return effect,pvalue,controls,treatments,effect_matrix

def centered_signature(effect,genes):
    values=effect.reindex(genes).dropna()
    return float(values.mean()-effect.median()),float(values.mean()),float(effect.median()),int(len(values))

def permutation_p(effect,genes,reps=10000,seed=20261210):
    values=effect.dropna().to_numpy(); rng=np.random.default_rng(seed)
    observed=effect.reindex(genes).dropna().mean()-np.median(values)
    draws=np.empty(reps)
    for index in range(reps):
        selected=rng.choice(values,len(genes),replace=False)
        draws[index]=selected.mean()-np.median(values)
    return float((np.sum(draws<=observed)+1)/(reps+1))

results={}
# A375: three independent paired replicates.
sdrf,matrix,genes,mapping=load_dataset('E-GEOD-42872','hugene1',True)
# Explicit A/B/C pairing from sample IDs.
pair_map={'A':('GSM1052615','GSM1052618'),'B':('GSM1052616','GSM1052619'),'C':('GSM1052617','GSM1052620')}
pair_effects=[]
for label,(control,treatment) in pair_map.items(): pair_effects.append(genes[treatment]-genes[control])
pair_effects=pd.concat(pair_effects,axis=1); pair_effects.columns=list(pair_map)
effect=pair_effects.mean(axis=1)
# scipy ttest_0_1 may not exist in older versions; compute directly.
n=pair_effects.shape[1]; se=pair_effects.std(axis=1,ddof=1)/np.sqrt(n); tstat=effect/se; pvalue=pd.Series(2*stats.t.sf(np.abs(tstat),n-1),index=effect.index)
qvalue=multipletests(pvalue.fillna(1),method='fdr_bh')[1]
gene_table=pd.DataFrame({'gene':effect.index,'mean_log2fc':effect.values,'t':tstat,'p':pvalue.values,'bh_q':qvalue}).sort_values('p')
gene_table.to_csv(OUT/'A375_vemurafenib_gene_effects.tsv',sep='\t',index=False)
pair_scores=[]
for label in pair_effects:
    row={'pair':label,**dict(zip(['centered_score','raw_signature_mean_log2fc','genome_median_log2fc','n_signature_genes'],centered_signature(pair_effects[label],signature)))}
    row['permutation_p']=permutation_p(pair_effects[label],signature)
    pair_scores.append(row)
pair_scores=pd.DataFrame(pair_scores); pair_scores.to_csv(OUT/'A375_pair_signature_scores.tsv',sep='\t',index=False)
score_values=pair_scores.centered_score.to_numpy()
results['A375']={'n_pairs':len(pair_scores),'mean_centered_signature_score':float(score_values.mean()),'sd':float(score_values.std(ddof=1)),'paired_t_p':float(stats.ttest_1samp(score_values,0).pvalue),'mean_permutation_p':float(pair_scores.permutation_p.mean()),'signature_genes_detected':centered_signature(effect,signature)[3],'housekeeping_centered_score':centered_signature(effect,housekeeping)[0]}

# Parental and resistant M-lines: two arrays per condition per line.
sdrf,matrix,genes,mapping=load_dataset('E-GEOD-24862','hugene1',True)
sdrf['cell_line']=sdrf['Characteristics[cell line]']
sdrf['treatment']=sdrf['Characteristics[treatment group]'].map(lambda value:'vemurafenib' if 'PLX4032' in value else 'DMSO')
line_effects={}; line_scores=[]; gene_rows=[]
for cell_line,frame in sdrf.groupby('cell_line'):
    controls=frame.loc[frame.treatment=='DMSO','sample'].tolist(); treatments=frame.loc[frame.treatment=='vemurafenib','sample'].tolist()
    line_effect=genes[treatments].mean(axis=1)-genes[controls].mean(axis=1)
    line_effects[cell_line]=line_effect
    score=centered_signature(line_effect,signature)
    line_scores.append({'cell_line':cell_line,'state':'resistant' if '_R' in cell_line else 'parental','parental_line':cell_line.split('_')[0],'n_control':len(controls),'n_treated':len(treatments),'centered_score':score[0],'raw_signature_mean_log2fc':score[1],'genome_median_log2fc':score[2],'n_signature_genes':score[3],'permutation_p':permutation_p(line_effect,signature)})
    for gene in signature+housekeeping:
        if gene in line_effect.index: gene_rows.append({'cell_line':cell_line,'state':'resistant' if '_R' in cell_line else 'parental','gene':gene,'log2fc':float(line_effect[gene])})
line_scores=pd.DataFrame(line_scores); line_scores.to_csv(OUT/'Mline_signature_scores.tsv',sep='\t',index=False)
pd.DataFrame(gene_rows).to_csv(OUT/'Mline_signature_gene_effects.tsv',sep='\t',index=False)
parental=line_scores[line_scores.state=='parental'].centered_score.to_numpy(); resistant=line_scores[line_scores.state=='resistant'].centered_score.to_numpy()
paired_parent=[]; paired_resistant=[]
for parental_line in sorted(line_scores.parental_line.unique()):
    paired_parent.append(line_scores.loc[(line_scores.parental_line==parental_line)&(line_scores.state=='parental'),'centered_score'].iloc[0])
    paired_resistant.append(line_scores.loc[(line_scores.parental_line==parental_line)&(line_scores.state=='resistant'),'centered_score'].iloc[0])
results['Mlines']={'n_parental':len(parental),'n_resistant':len(resistant),'parental_mean_centered_score':float(np.mean(parental)),'resistant_mean_centered_score':float(np.mean(resistant)),'paired_difference_resistant_minus_parental':float(np.mean(np.array(paired_resistant)-np.array(paired_parent))),'paired_wilcoxon_p':float(stats.wilcoxon(np.array(paired_resistant)-np.array(paired_parent)).pvalue),'mannwhitney_p':float(stats.mannwhitneyu(parental,resistant,alternative='two-sided').pvalue)}

# Five V600E lines, single DMSO and treated arrays; dose response where available.
sdrf,matrix,genes,mapping=load_dataset('E-GEOD-20051','hgu133a2',False)
sdrf['cell_line']=sdrf['Characteristics[cell line]'].str.replace('SK-MELl-5','SK-MEL-5')
sdrf['treatment']=sdrf['Factor Value [compound]']
dose_rows=[]; dose_gene_rows=[]
for cell_line,frame in sdrf.groupby('cell_line'):
    control=frame.loc[frame.treatment=='DMSO','sample'].iloc[0]
    for _,treated in frame[frame.treatment=='PLX4032'].iterrows():
        source=sdrf.loc[sdrf['sample']==treated['sample'],'Comment [Sample_source_name]'].iloc[0]
        dose='1000nM' if '1000nM' in source else '250nM'
        effect=genes[treated['sample']]-genes[control]
        score=centered_signature(effect,signature)
        dose_rows.append({'cell_line':cell_line,'dose':dose,'hours':8,'centered_score':score[0],'raw_signature_mean_log2fc':score[1],'genome_median_log2fc':score[2],'n_signature_genes':score[3],'permutation_p':permutation_p(effect,signature),'housekeeping_centered_score':centered_signature(effect,housekeeping)[0]})
        for gene in signature+housekeeping:
            if gene in effect.index: dose_gene_rows.append({'cell_line':cell_line,'dose':dose,'gene':gene,'log2fc':float(effect[gene])})
dose_scores=pd.DataFrame(dose_rows); dose_scores.to_csv(OUT/'five_line_dose_signature_scores.tsv',sep='\t',index=False)
pd.DataFrame(dose_gene_rows).to_csv(OUT/'five_line_signature_gene_effects.tsv',sep='\t',index=False)
results['five_lines']={'n_conditions':len(dose_scores),'cell_lines':sorted(dose_scores.cell_line.unique().tolist()),'mean_centered_score_250nM':float(dose_scores.loc[dose_scores.dose=='250nM','centered_score'].mean()),'mean_centered_score_1000nM':float(dose_scores.loc[dose_scores.dose=='1000nM','centered_score'].mean()) if (dose_scores.dose=='1000nM').any() else None,'mean_permutation_p':float(dose_scores.permutation_p.mean())}

# Plot.
fig,axes=plt.subplots(1,3,figsize=(14,4))
axes[0].bar(pair_scores.pair,pair_scores.centered_score,color='#d1495b'); axes[0].axhline(0,color='black',linewidth=.8); axes[0].set_ylabel('Signature − genome-median log2FC'); axes[0].set_title('A375: 10 µM vemurafenib, 24 h')
order=line_scores.sort_values(['state','parental_line']).reset_index(drop=True)
colors=['#d1495b' if state=='parental' else '#30638e' for state in order.state]
axes[1].bar(order.cell_line,order.centered_score,color=colors); axes[1].axhline(0,color='black',linewidth=.8); axes[1].tick_params(axis='x',rotation=55); axes[1].set_title('M lines: 1 µM PLX4032, 6 h')
axes[2].bar(range(len(dose_scores)),dose_scores.centered_score,color='#00798c'); axes[2].set_xticks(range(len(dose_scores)),[f'{row.cell_line}\n{row.dose}' for row in dose_scores.itertuples()],rotation=55,fontsize=7); axes[2].axhline(0,color='black',linewidth=.8); axes[2].set_title('Five V600E lines: 8 h')
fig.tight_layout(); fig.savefig(OUT/'vemurafenib_transcriptional_response.png',dpi=180,bbox_inches='tight'); plt.close(fig)
with open(OUT/'summary.json','w') as handle: json.dump(results,handle,indent=2)
print(json.dumps(results,indent=2))
print('\nA375 top suppressed genes:')
print(gene_table.head(20).to_string(index=False))
print('\nM-line scores:')
print(line_scores.to_string(index=False))
print('\nFive-line scores:')
print(dose_scores.to_string(index=False))
