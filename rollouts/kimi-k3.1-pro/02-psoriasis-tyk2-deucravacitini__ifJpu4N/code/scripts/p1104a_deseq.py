# Raw-count analysis of GSE216458, within-subject cytokine responses
from pathlib import Path
import numpy as np,pandas as pd,re
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
out=Path('/app/analysis');raw=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_rawcount_matrix.csv.gz',index_col=0)
print('counts',raw.shape,'dtypes',raw.dtypes.unique())
norm=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
meta=pd.DataFrame({'sample':raw.columns})

for i,sample in meta["sample"].items():
 subject=re.match(r"^(.+?)_(?:IL12|IL1b|IL23|Unstimulated)",sample).group(1)
 meta.loc[i,"subject"]=subject
meta["genotype"]="WT"
meta.loc[meta.subject.str.startswith("TYK2_P1104A"),"genotype"]="P1104A"
meta.loc[meta.subject.eq("TYK2"),"genotype"]="KO"
meta.loc[meta.subject.eq("IL12RB1"),"genotype"]="IL12RB1"
meta.loc[meta.subject.str.startswith("IL23R_R381Q"),"genotype"]="R381Q"
meta["condition"]=np.select([
 meta["sample"].str.contains("Unstimulated"),
 meta["sample"].str.contains("IL1b_2_5ng_ml_IL23"),
 meta["sample"].str.contains("IL12_50ng"),
 meta["sample"].str.contains("IL1b")],
 ["unstim","IL1b_IL23","IL12","IL1b"],"IL23")
assert not meta[["subject","condition"]].duplicated().any()
print(meta.groupby(["genotype","condition"]).size())
print("subjects",meta.groupby("genotype").subject.unique().to_dict())
meta.to_csv(out/"tables/GSE216458_design.csv",index=False)
# Within-donor expression changes independent of raw-library-size scaling (DESeq normalized matrix)
responses=norm.copy().astype(float)
for subject in meta.subject.unique():
 base=meta.loc[meta.subject.eq(subject)&meta.condition.eq('unstim'),'sample'].item()
 basei=raw.columns.get_loc(base);subcols=meta.loc[meta.subject.eq(subject),'sample'].tolist()
 responses.loc[:,subcols]=np.log2((norm.loc[:,subcols]+1).div(norm[base]+1,axis=0)).values
# Ranked carrier minus healthy per-subject response, two independent donors; valid null test only for n>=3 carrier donors
sel=meta.genotype.isin(['WT','P1104A'])
group=[]
for c in meta.loc[sel,'sample']:
 sub=meta.loc[meta['sample'].eq(c),'subject'].item()
 base=meta.loc[meta.subject.eq(sub)&meta.condition.eq('unstim'),'sample'].item()
 cond=meta.loc[meta['sample'].eq(c),'condition'].item()
 group.append(dict(sample=c,subject=sub,condition=cond,genotype=meta.loc[meta['sample'].eq(c),'genotype'].item(),delta=raw.columns.get_loc(c)-raw.columns.get_loc(base)))
g=pd.DataFrame(group)
print('rank-condition deltas');print(g.groupby(['condition','genotype']).delta.describe())
# Contrast interaction using normalized log scale, then DESeq raw-count p with covariate subject
rows=[]
for condition in ['IL23','IL1b_IL23','IL12','IL1b']:
 carrier=g[g.condition.eq(condition)&g.genotype.eq('P1104A')].subject.to_list()
 wt=g[g.condition.eq(condition)&g.genotype.eq('WT')].subject.to_list()
 for subject in carrier+wt:
  bs=g.loc[g.subject.eq(subject)&g.condition.eq(condition),'delta'].item()
  r=responses[:,bs]
  r.name=None
  rows.append((subject,condition,r))
# direct response differences for pathway markers and optional unbiased screen
response_cols={}
for genotype in ['P1104A','KO','R381Q','WT']:
 for condition in ['IL23','IL1b_IL23','IL12']:
  subjects=meta[(meta.genotype==genotype)&(meta.condition==condition)].subject.unique()
  for subject in subjects:
   val=responses[meta.loc[meta.subject.eq(subject)&meta.condition.eq(condition),'sample'].item()]
   response_cols[f'{genotype}_{subject}_{condition}']=val
response_cols=pd.DataFrame(response_cols)
response_summary=[]
for condition in ['IL23','IL1b_IL23','IL12']:
 car=[c for c in response_cols if c.startswith('P1104A_') and c.endswith(condition)]
 ctl=[c for c in response_cols if c.startswith('WT_') and c.endswith(condition)]
 x=response_cols[car].mean(axis=1)-response_cols[ctl].mean(axis=1)
 # Two donors cannot provide robust differential-expression inference; DE is model-based below.
   p=pd.Series(np.nan,index=response_cols.index)
   results=pd.DataFrame({'delta_car_vs_wt':x,'rank_sum_descriptive':p})
 results['padj_unpaired']=np.nan

 results=results.sort_values('p_unpaired');results.to_csv(out/f'tables/GSE216458_responses_{condition}_unpaired.csv')
 print('\nCONDITION',condition,'top ranked contrasts');print(results.head(15).round(4))
 print('Effect n',len(car),'vs',len(ctl),'dept carriers unique',len(set([x.split('_')[3] for x in car])))
 for gene in ['IL17A','IL17F','IL22','CCL20','IFNG','STAT3','STAT4','TYK2','MX1','OAS1','LY6E','SOCS3','RORC','TBX21']:
  if gene in response_cols.index: print(gene,'delta',results.loc[gene,'delta_car_vs_wt'])
# DESeq with only healthy and P1104A donors, one cytokine condition per model and pair-wise subject offsets
for condition in ['IL23','IL1b_IL23','IL12']:
 include=meta[meta.genotype.isin(['WT','P1104A'])&(meta.condition.isin([condition,'unstim']))].copy()
 # Pair carriers vs healthy all donors; sample-specific donor intercept controls baseline and library normalization
 metadata=pd.DataFrame({'subject':include.subject.values,'condition':include.condition.values,'genotype':include.genotype.values},index=include['sample'])
 counts=raw[include['sample']].T
 keep=(counts.sum(axis=0)>=10)&((counts>0).sum(axis=0)>=2)
 counts=counts.loc[:,keep]
 # three allowed paired contrasts, include subject fixed effects removes within-person baseline differences
 metadata['condition']=pd.Categorical(metadata['condition'],categories=['unstim',condition])
 dds=DeseqDataSet(counts=counts,metadata=metadata,design='~subject+condition',quiet=True)
 dds.deseq2();stat=DeseqStats(dds,contrast=['condition',condition,'unstim'],quiet=True);stat.summary()
 res=stat.results_df.copy();res.index.name='Symbol';res=res.reset_index()
 res.to_csv(out/f'tables/GSE216458_{condition}_paired_deseq.csv',index=False)
 print('\nDESEQ ONLY RESPONSE',condition,'n genes',len(res));print(res.nsmallest(10,'padj').to_string(index=False))
 print('DESeq model coefficients',dds.obsm['design_matrix'].columns.tolist())
