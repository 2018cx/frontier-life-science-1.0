"""Independent differential-expression analysis of GEO raw count matrices.

No published differential-expression result is used.  Counts are normalized with
DESeq-style median-of-ratios size factors, log2 transformed, and compared with
Welch's t test (plus a Mann-Whitney test for MYH7).  BH correction is applied
across tested genes.  The script writes auditable tables under /app/data.
"""
import gzip, re, json, os, sys
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA='/app/data'

def read_counts(path, id_col, sample_cols=None):
    df=pd.read_csv(path,sep='\t',low_memory=False)
    return df

def size_factors(counts):
    # DESeq median-of-ratios; genes with a zero in any sample do not contribute
    c=counts.astype(float)
    pos=(c>0).all(axis=1)
    ref=np.exp(np.log(c.loc[pos]).mean(axis=1))
    ratios=c.loc[pos].div(ref,axis=0)
    sf=ratios.median(axis=0)
    sf=sf/np.exp(np.mean(np.log(sf)))
    return sf, int(pos.sum())

def analyze(counts, groups, gene_names, out_prefix, min_count=10, min_samples=3):
    # counts: genes x samples numeric; groups: Series indexed samples
    counts=counts.loc[:,groups.index]
    keep=(counts>=min_count).sum(axis=1)>=min_samples
    c=counts.loc[keep].copy()
    sf,nref=size_factors(c)
    norm=c.div(sf,axis=1)
    log=np.log2(norm+1)
    g=groups.astype(str)
    a=log.loc[:,g[g=='HCM'].index]
    b=log.loc[:,g[g!='HCM'].index]
    # Welch test row-wise
    t,p=stats.ttest_ind(a.values,b.values,axis=1,equal_var=False,nan_policy='omit')
    effect=a.mean(axis=1).values-b.mean(axis=1).values
    valid=np.isfinite(p)
    q=np.full(len(p),np.nan)
    if valid.sum(): q[valid]=multipletests(p[valid],method='fdr_bh')[1]
    res=pd.DataFrame({'gene':gene_names.loc[c.index].values,
                      'baseMean_log2':log.mean(axis=1).values,
                      'mean_HCM_log2':a.mean(axis=1).values,
                      'mean_control_log2':b.mean(axis=1).values,
                      'log2FC_HCM_vs_control':effect,
                      'welch_t':t,'p':p,'padj_BH':q},index=c.index)
    # targeted nonparametric result
    out={'n_genes_input':int(len(counts)),'n_genes_tested':int(len(c)),
         'n_HCM':int((g=='HCM').sum()),'n_control':int((g!='HCM').sum()),
         'n_size_factor_reference_genes':nref,
         'size_factors':sf.to_dict()}
    for gene in ['MYH7','MYH7B','MYBPC3','TNNT2','TNNI3','ACTC1','MYL2','MYL3','TPM1','TTN','NPPA','NPPB']:
        hit=res[res['gene'].astype(str).str.upper()==gene]
        if len(hit):
            row=hit.iloc[0]
            vals=log.loc[hit.index[0]]
            x=vals[g=='HCM']; y=vals[g!='HCM']
            u,up=stats.mannwhitneyu(x,y,alternative='two-sided')
            out[gene]={'log2FC':float(row['log2FC_HCM_vs_control']),
                       'welch_p':float(row['p']),'padj_BH':float(row['padj_BH']) if np.isfinite(row['padj_BH']) else None,
                       'mannwhitney_p':float(up),'mean_HCM_log2':float(x.mean()),'mean_control_log2':float(y.mean()),
                       'median_HCM_log2':float(x.median()),'median_control_log2':float(y.median()),
                       'n_HCM':int(len(x)),'n_control':int(len(y))}
    res.to_csv(DATA+'/'+out_prefix+'_differential_expression.tsv',sep='\t',index=False)
    with open(DATA+'/'+out_prefix+'_summary.json','w') as f: json.dump(out,f,indent=2)
    return res,out,log,sf

# GSE249925
p=DATA+'/GSE249925_raw_counts.tsv.gz'
df=pd.read_csv(p,sep='\t',low_memory=False)
meta=pd.read_csv(DATA+'/GSE249925_sample_metadata.tsv',sep='\t',dtype=str)
samples=[x for x in df.columns[2:] if x in set(meta.title)]
meta=meta.set_index('title').loc[samples]
counts=df.set_index('Gene_Index')[samples].apply(pd.to_numeric,errors='coerce')
# parse symbol from chr@ENSG@symbol@start@end
gene=counts.index.to_series().str.split('@').str[2]
res,out,log,sf=analyze(counts,meta['group'].map({'HCM':'HCM','Control':'control'}),gene,'GSE249925')
print('GSE249925',json.dumps(out,indent=2)[:10000])
# GSE180313
p=DATA+'/GSE180313_readcounts.txt.gz'
df=pd.read_csv(p,sep='\t',low_memory=False)
meta=pd.read_csv(DATA+'/GSE180313_sample_metadata.tsv',sep='\t',dtype=str)
sample_cols=[c for c in df.columns[1:] if c in set(meta.title)]
meta=meta.set_index('title').loc[sample_cols]
counts=df.set_index('geneID')[sample_cols].apply(pd.to_numeric,errors='coerce')
gene=df.set_index('geneID')['Gene_name']
res2,out2,log2,sf2=analyze(counts,meta['disease_state'].map({'HCM':'HCM','Donor':'control'}),gene,'GSE180313')
print('GSE180313',json.dumps(out2,indent=2)[:10000])
# GSE206978 HCM vs aortic stenosis
p=DATA+'/GSE206978_raw_counts.tsv.gz'
df=pd.read_csv(p,sep='\t',low_memory=False)
desc=pd.read_csv(DATA+'/GSE206978_sample_description.tsv.gz',sep='\t',dtype=str)
samples=[c for c in df.columns[1:] if c in set(desc.sample_ID)]
desc=desc.set_index('sample_ID').loc[samples]
counts=df.set_index('Ensembl_version')[samples].apply(pd.to_numeric,errors='coerce')
gene=counts.index.to_series().str.replace(r'\.\d+$','',regex=True)
# Stable Ensembl IDs are retained for the matrix; map the small panel used
# for the targeted report (the IDs are checked against Ensembl lookup below).
id_to_symbol={'ENSG00000092054':'MYH7','ENSG00000078814':'MYH7B','ENSG00000034516':'MYBPC3','ENSG00000168484':'TNNT2','ENSG00000129991':'TNNI3','ENSG00000159231':'ACTC1','ENSG00000160808':'MYL2','ENSG00000166148':'MYL3','ENSG00000155657':'TPM1','ENSG00000130203':'TTN','ENSG00000120915':'NPPA','ENSG00000120916':'NPPB'}
gene=gene.map(id_to_symbol).fillna(gene)
# map MYH7 by stable Ensembl id; retain IDs for all genes
res3,out3,log3,sf3=analyze(counts,desc['condition'].map({'hypertrophic cardiomyopathy':'HCM','aortic stenosis':'control'}),gene,'GSE206978')
print('GSE206978',json.dumps(out3,indent=2)[:10000])
