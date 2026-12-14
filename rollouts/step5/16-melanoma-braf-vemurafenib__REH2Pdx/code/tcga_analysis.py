from pathlib import Path
import glob, json, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
ROOT=Path('/app')
OUT=ROOT/'analysis'/'tcga_results'
OUT.mkdir(parents=True,exist_ok=True)
BASE=ROOT/'data/tcga_skcm/extracted'
core=['Hugo_Symbol','Entrez_Gene_Id','Chromosome','Start_position','End_position','Strand','Variant_Classification','Variant_Type','Reference_Allele','Tumor_Seq_Allele1','Tumor_Seq_Allele2','Tumor_Sample_Barcode','Mutation_Status','Protein_Change','cDNA_Change','Codon_Change']

def load_maf(kind):
    frames=[]
    for filename in glob.glob(str(BASE/f'*Mutation_Packager_{kind}*/*.maf.txt')):
        header=pd.read_csv(filename,sep='\t',nrows=0,encoding='latin1').columns
        use=[column for column in core if column in header]
        if kind=='Raw_Calls':
            use=list(dict.fromkeys(use+['t_alt_count','t_ref_count']))
        frame=pd.read_csv(filename,sep='\t',usecols=use,encoding='latin1',low_memory=False)
        frames.append(frame)
    return pd.concat(frames,ignore_index=True)

calls=load_maf('Calls')
calls['sample']=calls.Tumor_Sample_Barcode.str[:12]
calls['sample_type']=calls.Tumor_Sample_Barcode.str.split('-').str[3].str[:2]
calls=calls[calls.sample_type.isin(['01','06'])].copy()
calls['specimen_type']=calls.sample_type.map({'01':'primary','06':'metastatic'})
calls=calls.drop_duplicates(subset=['sample','Hugo_Symbol','Chromosome','Start_position','Reference_Allele','Tumor_Seq_Allele2'])
calls.to_csv(OUT/'malignant_tumor_maf_core.tsv',sep='\t',index=False)
samples=sorted(calls['sample'].unique())
raw=load_maf('Raw_Calls')
raw['sample']=raw.Tumor_Sample_Barcode.str[:12]
raw_braf=raw[(raw.Hugo_Symbol=='BRAF') & (raw.Protein_Change=='p.V600E')].copy()
raw_braf['vaf']=raw_braf.t_alt_count/(raw_braf.t_alt_count+raw_braf.t_ref_count)
raw_braf['depth']=raw_braf.t_alt_count+raw_braf.t_ref_count
raw_braf=raw_braf.groupby('sample').agg(vaf=('vaf','median'),depth=('depth','median'),alt=('t_alt_count','max'),ref=('t_ref_count','max')).reset_index()
raw_braf.to_csv(OUT/'braf_v600e_raw_allele_counts.tsv',sep='\t',index=False)

sample_table=pd.DataFrame({'sample':samples})
specimen_type=calls.drop_duplicates('sample').set_index('sample').specimen_type
sample_table['specimen_type']=sample_table['sample'].map(specimen_type)
def mutation_mask(gene,classes=None,protein_regex=None):
    mask=(calls.Hugo_Symbol==gene)
    if classes: mask &= calls.Variant_Classification.isin(classes)
    if protein_regex: mask &= calls.Protein_Change.fillna('').str.contains(protein_regex,regex=True)
    return set(calls.loc[mask,'sample'])
lof_classes={'Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Splice_Site','Nonstop_Mutation'}
v600e=mutation_mask('BRAF',protein_regex=r'^p\.V600E$')
v600_other=mutation_mask('BRAF',protein_regex=r'^p\.V600[KMGDR]$')
braf_other=mutation_mask('BRAF',classes={'Missense_Mutation'},protein_regex=r'^(?!p\.V600E$)')
hotspot=r'^p\.(G12|G13|Q61|A59|A146|K117|G60)'
nras=mutation_mask('NRAS',classes={'Missense_Mutation'},protein_regex=hotspot)
kras=mutation_mask('KRAS',classes={'Missense_Mutation'},protein_regex=hotspot)
nf1=mutation_mask('NF1',classes=lof_classes)
map2k=mutation_mask('MAP2K1') | mutation_mask('MAP2K2')
for name,values in [('braf_v600e',v600e),('braf_v600_other',v600_other),('braf_other_missense',braf_other),('nras_hotspot',nras),('kras_hotspot',kras),('nf1_lof',nf1),('map2k_mutation',map2k)]:
    sample_table[name]=sample_table['sample'].isin(values)
sample_table['nras_or_kras_hotspot']=sample_table.nras_hotspot|sample_table.kras_hotspot
sample_table['other_mapk']=sample_table.nras_or_kras_hotspot|sample_table.nf1_lof
sample_table['any_canonical_mapk']=sample_table.braf_v600e|sample_table.braf_other_missense|sample_table.other_mapk
sample_table['exclusive_group']=np.select([
    sample_table.braf_v600e,
    sample_table.braf_other_missense,
    sample_table.nras_or_kras_hotspot,
    sample_table.nf1_lof],
    ['BRAF_V600E','BRAF_other','NRAS_KRAS_hotspot','NF1_LOF'],default='No_canonical_MAPK')
calls['is_nonsynonymous']=calls.Variant_Classification.isin({'Missense_Mutation','Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Nonstop_Mutation','In_Frame_Del','In_Frame_Ins'})
tmb=calls[calls.is_nonsynonymous].groupby('sample').size().rename('nonsynonymous_mutations')
sample_table['nonsynonymous_mutations']=sample_table['sample'].map(tmb)
sample_table=sample_table.merge(raw_braf,on='sample',how='left')
clin_file=glob.glob(str(BASE/'**/*clin.merged.picked.txt'),recursive=True)[0]
clin=pd.read_csv(clin_file,sep='\t',index_col=0).T.reset_index().rename(columns={'index':'sample_lower','Hybridization REF':'sample_lower'})
clin['sample']=clin['sample_lower'].str.upper()
clin['age']=pd.to_numeric(clin['years_to_birth'],errors='coerce')
clin=clin[['sample','age','gender']].rename(columns={'gender':'sex'})
sample_table=sample_table.merge(clin,on='sample',how='left')
sample_table.to_csv(OUT/'sample_groups.tsv',sep='\t',index=False)

def wilson(k,n):
    z=stats.norm.ppf(.975); p=k/n
    den=1+z*z/n; center=(p+z*z/(2*n))/den
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return center-half,center+half
n_total=len(sample_table); n_v600=int(sample_table.braf_v600e.sum())
vaf_values=sample_table.loc[sample_table.braf_v600e,'vaf'].dropna()
summary={
    'malignant_tumour_samples':n_total,
    'braf_v600e_n':n_v600,
    'braf_v600e_fraction':n_v600/n_total,
    'braf_v600e_wilson95':wilson(n_v600,n_total),
    'braf_v600e_fraction_among_braf_missense':n_v600/int(sample_table.braf_other_missense.add(sample_table.braf_v600e).sum()),
    'braf_v600e_vaf_median':float(vaf_values.median()),
    'braf_v600e_vaf_iqr':[float(vaf_values.quantile(.25)),float(vaf_values.quantile(.75))],
    'braf_v600e_vaf_gt_0_2_fraction':float((vaf_values>.2).mean()),
    'braf_v600e_raw_depth_median':float(sample_table.loc[sample_table.braf_v600e,'depth'].median()),
    'group_counts':sample_table.exclusive_group.value_counts().to_dict(),
    'alteration_counts':{column:int(sample_table[column].sum()) for column in ['braf_v600e','braf_v600_other','braf_other_missense','nras_hotspot','kras_hotspot','nf1_lof','other_mapk','any_canonical_mapk']},
}
# Mutual exclusivity and co-occurrence.
a=int((sample_table.braf_v600e & sample_table.other_mapk).sum())
b=n_v600-a
c=int((~sample_table.braf_v600e & sample_table.other_mapk).sum())
d=n_total-a-b-c
odds,pvalue=stats.fisher_exact([[a,b],[c,d]],alternative='two-sided')
summary['braf_v600e_vs_nras_kras_nf1']={'both':a,'v600e_only':b,'other_only':c,'neither':d,'fisher_odds_ratio':float(odds),'fisher_p':float(pvalue)}
# Expected overlap under independence.
expected=n_v600*sample_table.other_mapk.sum()/n_total
summary['braf_v600e_vs_nras_kras_nf1']['expected_overlap_independence']=float(expected)

# RPPA: malignant primary/metastatic tumors, median across technical aliquots.
rppa_file=glob.glob(str(BASE/'**/*protein_normalization*data.txt'),recursive=True)[0]
rppa=pd.read_csv(rppa_file,sep='\t',skiprows=[1])
rppa=rppa.rename(columns={rppa.columns[0]:'protein'}).set_index('protein')
rppa=rppa.loc[:,[column for column in rppa if column.startswith('TCGA-') and len(column.split('-'))>3 and column.split('-')[3][:2] in ('01','06')]]
rppa.columns=[column[:12] for column in rppa.columns]
rppa=rppa.T.groupby(level=0).median()
rppa.index.name='sample'
rppa.reset_index().to_csv(OUT/'rppa_primary_aliquot_median.tsv',sep='\t',index=False)
rppa_long=rppa.reset_index().melt(id_vars='sample',var_name='protein',value_name='value')
rppa_long=rppa_long.merge(sample_table,on='sample',how='inner')
primary_markers=['MEK1_pS217_S221','MAPK_pT202_Y204','p90RSK_pT359_S363']
secondary_markers=['B-Raf','MEK1','ERK2','p90RSK','Cyclin_D1','c-Myc']
results=[]
for protein in primary_markers+secondary_markers:
    frame=rppa_long[(rppa_long.protein==protein)&rppa_long.value.notna()].copy()
    model_frame=frame[['sample','value','braf_v600e','age','sex','exclusive_group','specimen_type']].dropna(subset=['value','age','sex'])
    model_frame['sex']=model_frame.sex.astype(str).str.upper()
    model_frame['braf_v600e']=model_frame.braf_v600e.astype(int)
    model=smf.ols('value ~ braf_v600e + age + C(sex) + C(specimen_type)',data=model_frame).fit(cov_type='HC3')
    ci=model.conf_int().loc['braf_v600e']
    medians=frame.groupby('exclusive_group').value.median().to_dict()
    counts=frame.groupby('exclusive_group').size().to_dict()
    sensitivity=np.nan
    if protein in primary_markers:
        total={'MEK1_pS217_S221':'MEK1','MAPK_pT202_Y204':'ERK2','p90RSK_pT359_S363':'p90RSK'}[protein]
        temp=rppa_long[rppa_long.protein.isin([protein,total])].pivot(index='sample',columns='protein',values='value').reset_index()
        temp=temp.merge(sample_table,on='sample').dropna(subset=[protein,total,'age','sex'])
        temp['braf_v600e']=temp.braf_v600e.astype(int)
        if len(temp)>30:
            sensitivity_model=smf.ols(f'Q("{protein}") ~ braf_v600e + Q("{total}") + age + C(sex)',data=temp).fit(cov_type='HC3')
            sensitivity=float(sensitivity_model.params['braf_v600e'])
    results.append({'protein':protein,'n':len(model_frame),'effect_v600e_vs_other':float(model.params['braf_v600e']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(model.pvalues['braf_v600e']),'effect_additional_total_adjustment':sensitivity,'median_BRAF_V600E':medians.get('BRAF_V600E',np.nan),'median_NRAS_KRAS_hotspot':medians.get('NRAS_KRAS_hotspot',np.nan),'median_No_canonical_MAPK':medians.get('No_canonical_MAPK',np.nan),'n_BRAF_V600E':counts.get('BRAF_V600E',0),'n_NRAS_KRAS_hotspot':counts.get('NRAS_KRAS_hotspot',0),'n_No_canonical_MAPK':counts.get('No_canonical_MAPK',0)})
rppa_stats=pd.DataFrame(results)
rppa_stats['bh_q']=multipletests(rppa_stats.p,method='fdr_bh')[1]
rppa_stats.to_csv(OUT/'rppa_association_stats.tsv',sep='\t',index=False)

# RNA counts: raw_count rows only; median-of-ratios normalization.
rna_file=glob.glob(str(BASE/'**/*RSEM_genes__data.data.txt'),recursive=True)[0]
rna=pd.read_csv(rna_file,sep='\t',skiprows=[1])
rna=rna.loc[:,~rna.columns.str.endswith(('.1','.2'))]
rna=rna.rename(columns={rna.columns[0]:'gene'})
rna['symbol']=rna.gene.str.split('|').str[0]
rna=rna.groupby('symbol').sum(numeric_only=True)
rna=rna.loc[:,[column for column in rna if column.startswith('TCGA-') and len(column.split('-'))>3 and column.split('-')[3][:2] in ('01','06')]]
rna.columns=[column[:12] for column in rna.columns]
rna=rna.T.groupby(level=0).median().T
positive=rna>0
geometric=np.exp(np.log(rna.where(positive)).mean(axis=1,skipna=True))
keep=(rna>=10).sum(axis=1)>=max(20,int(.2*rna.shape[1]))
size=(rna.loc[keep].div(geometric[keep],axis=0)).median(axis=0)
normalized_rna=rna.div(size,axis=1)
library_size=normalized_rna.sum(axis=0)
logcpm=np.log2((normalized_rna+.5).div(library_size,axis=1)*1e6+1)
selected_genes=['BRAF','DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5','CCND1','MYC','MAP2K1','MAP2K2','MAPK1','MAPK3']
selected_genes=[gene for gene in selected_genes if gene in logcpm.index]
expression=logcpm.loc[selected_genes].T.reset_index().rename(columns={'index':'sample'})
expression=expression.merge(sample_table,on='sample')
expression.to_csv(OUT/'selected_mapk_gene_logcpm.tsv',sep='\t',index=False)
expr_results=[]
for gene in selected_genes:
    frame=expression[['sample',gene,'braf_v600e','exclusive_group','age','sex','nonsynonymous_mutations','specimen_type']].dropna()
    if len(frame)<50: continue
    frame['sex']=frame.sex.astype(str).str.upper()
    frame['braf_v600e']=frame.braf_v600e.astype(int)
    frame['log_tmb']=np.log1p(frame.nonsynonymous_mutations)
    model=smf.ols(f'Q("{gene}") ~ braf_v600e + age + C(sex) + C(specimen_type) + log_tmb',data=frame).fit(cov_type='HC3')
    ci=model.conf_int().loc['braf_v600e']
    expr_results.append({'gene':gene,'n':len(frame),'effect_v600e_vs_other_log2cpm':float(model.params['braf_v600e']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(model.pvalues['braf_v600e'])})
expr_stats=pd.DataFrame(expr_results)
expr_stats['bh_q']=multipletests(expr_stats.p,method='fdr_bh')[1]
expr_stats.to_csv(OUT/'mapk_gene_association_stats.tsv',sep='\t',index=False)
summary['rppa_primary_markers']=rppa_stats[rppa_stats.protein.isin(primary_markers)].to_dict(orient='records')
summary['rppa_secondary_markers']=rppa_stats[~rppa_stats.protein.isin(primary_markers)].to_dict(orient='records')
summary['selected_expression']=expr_stats.to_dict(orient='records')

# Plots.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,3,figsize=(13,4))
counts=sample_table.exclusive_group.value_counts().reindex(['BRAF_V600E','BRAF_other','NRAS_KRAS_hotspot','NF1_LOF','No_canonical_MAPK']).fillna(0)
axes[0].bar(counts.index,counts.values,color=['#d1495b','#edae49','#00798c','#30638e','#9aa0a6'])
axes[0].set_ylabel('Malignant tumours'); axes[0].tick_params(axis='x',rotation=35)
axes[0].set_title(f'TCGA-SKCM MAPK genotype (n={n_total})')
for protein in primary_markers:
    frame=rppa_long[rppa_long.protein==protein]
    groups=['BRAF_V600E','NRAS_KRAS_hotspot','No_canonical_MAPK']
    axes[1].boxplot([frame.loc[frame.exclusive_group==group,'value'].dropna() for group in groups],positions=range(3),widths=.55,showfliers=False,medianprops={'color':'black'})
axes[1].set_xticks(range(3),['V600E','NRAS/KRAS','No MAPK']); axes[1].set_ylabel('Normalized RPPA value'); axes[1].set_title('MAPK phosphorylation')
axes[1].set_title('pMEK, pERK and p90RSK phosphorylation')
axes[2].hist(vaf_values,bins=20,color='#30638e',edgecolor='white'); axes[2].axvline(vaf_values.median(),color='#d1495b',linestyle='--',label=f'Median {vaf_values.median():.2f}')
axes[2].set_xlabel('BRAF V600E variant allele fraction'); axes[2].set_ylabel('Tumours'); axes[2].set_title('Raw allele counts'); axes[2].legend(frameon=False)
fig.tight_layout(); fig.savefig(OUT/'tcga_overview.png',dpi=180,bbox_inches='tight'); plt.close(fig)

with open(OUT/'summary.json','w') as handle: json.dump(summary,handle,indent=2,default=lambda value: float(value) if isinstance(value,(np.floating,np.integer)) else value)
print(json.dumps(summary,indent=2,default=lambda value: float(value) if isinstance(value,(np.floating,np.integer)) else value))
