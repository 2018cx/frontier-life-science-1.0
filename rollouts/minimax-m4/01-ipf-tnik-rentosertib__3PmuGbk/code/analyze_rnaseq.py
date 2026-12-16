#!/usr/bin/env python3
"""Independent raw-count/FPKM analyses of TNIK in IPF lung and fibroblast datasets.

All count models use PyDESeq2. Repeated regions are collapsed to donor-level
pseudobulk before inference when the GEO design contains multiple samples per donor.
"""
import os, re, glob, json, warnings
import numpy as np
import pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings('ignore')
RAW='/app/data/raw/geo'; TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
os.makedirs(TAB,exist_ok=True); os.makedirs(LOG,exist_ok=True)
CONTROLS=['TNIK','COL1A1','COL1A2','COL3A1','ACTA2','CCN2','FN1','POSTN','CTHRC1']
summary=[]

# Ensembl-to-symbol map from a GEO raw-count annotation table (not an external answer set).
ann=pd.read_csv(f'{RAW}/GSE199949_raw.counts.txt.gz',sep='\t',usecols=['ENS_ID','Symbol'])
ens_to_symbol=dict(zip(ann.ENS_ID.astype(str),ann.Symbol.astype(str)))

def welch(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    t,p=stats.ttest_ind(x,y,equal_var=False)
    diff=x.mean()-y.mean()
    se=np.sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y))
    df=(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y))**2/((x.var(ddof=1)/len(x))**2/(len(x)-1)+(y.var(ddof=1)/len(y))**2/(len(y)-1))
    crit=stats.t.ppf(.975,df)
    sp=np.sqrt(((len(x)-1)*x.var(ddof=1)+(len(y)-1)*y.var(ddof=1))/(len(x)+len(y)-2))
    g=diff/sp*(1-3/(4*(len(x)+len(y))-9))
    return dict(n_treatment=len(x),n_reference=len(y),mean_treatment=x.mean(),mean_reference=y.mean(),log2_difference=diff,ci95_low=diff-crit*se,ci95_high=diff+crit*se,t=t,df=df,p=p,hedges_g=g)

def paired(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); d=x-y
    t,p=stats.ttest_rel(x,y)
    se=d.std(ddof=1)/np.sqrt(len(d)); crit=stats.t.ppf(.975,len(d)-1)
    return dict(n_pairs=len(d),mean_treatment=x.mean(),mean_reference=y.mean(),log2_difference=d.mean(),ci95_low=d.mean()-crit*se,ci95_high=d.mean()+crit*se,t=t,df=len(d)-1,p=p)

def run_deseq(label,counts,meta,design,contrast,target_map,fit_type='parametric'):
    counts=counts.loc[meta.index].astype(int)
    assert not counts.index.duplicated().any(), label+' duplicate samples'
    assert not counts.columns.duplicated().any(), label+' duplicate genes'
    dds=DeseqDataSet(counts=counts,metadata=meta,design=design,fit_type=fit_type,quiet=True,n_cpus=6)
    dds.deseq2()
    ds=DeseqStats(dds,contrast=contrast,quiet=True,n_cpus=6)
    ds.summary()
    res=ds.results_df.copy(); res.index.name='gene_id'; res.to_csv(f'{TAB}/{label}_deseq2.csv.gz')
    norm=pd.DataFrame(dds.layers['normed_counts'],index=dds.obs_names,columns=dds.var_names)
    keep=[]; rows=[]
    for gid,sym in target_map.items():
        if gid in res.index:
            r=res.loc[gid]
            keep.append((gid,sym))
            rows.append(dict(gene_id=gid,symbol=sym,baseMean=r.baseMean,log2FoldChange=r.log2FoldChange,lfcSE=r.lfcSE,stat=r.stat,pvalue=r.pvalue,padj=r.padj))
    out=pd.DataFrame(rows)
    # Add normalized group means for every metadata column that is categorical.
    for col in meta.columns:
        if meta[col].nunique(dropna=True)<=20:
            for level in sorted(meta[col].dropna().astype(str).unique()):
                ids=meta.index[meta[col].astype(str)==level]
                out['normmean_'+re.sub(r'[^A-Za-z0-9]+','_',col)+'_'+re.sub(r'[^A-Za-z0-9]+','_',level)]=[norm.loc[ids,g].mean() for g,_ in keep]
    out.to_csv(f'{TAB}/{label}_target_controls.tsv',sep='\t',index=False)
    sig=res[(res.padj<.05)&res.log2FoldChange.notna()]
    rec=dict(label=label,method='PyDESeq2',design=design,contrast=contrast,n_samples=len(meta),n_genes=res.shape[0],n_fdr05=len(sig),n_up_fdr05=int((sig.log2FoldChange>0).sum()),n_down_fdr05=int((sig.log2FoldChange<0).sum()))
    t=out[out.symbol=='TNIK']
    if len(t):
        rec.update({k:t.iloc[0][k] for k in ['gene_id','baseMean','log2FoldChange','lfcSE','pvalue','padj']})
    summary.append(rec)
    print(json.dumps(rec),flush=True)
    return res,out,norm

# GSE92592: independent whole-lung RNA-seq, 20 IPF vs 19 controls.
meta=pd.read_csv(f'{TAB}/GSE92592_samples.tsv',sep='\t').set_index('title')
meta['disease']=np.where(meta.characteristics.str.contains('Idiopathic',case=False),'IPF','Control')
c=pd.read_csv(f'{RAW}/GSE92592_gene.counts.txt.gz',sep='\t',index_col=0).T
c=c.loc[meta.index]
symmap={g:re.split(r'\.chr',g)[0] for g in c.columns if re.split(r'\.chr',g)[0] in CONTROLS}
run_deseq('GSE92592_IPF_vs_Control',c,meta[['disease']],'~ disease',['disease','IPF','Control'],symmap)

# GSE301181: primary lung fibroblasts, 33 IPF vs 10 controls.
meta=pd.read_csv(f'{TAB}/GSE301181_samples.tsv',sep='\t').set_index('title')
meta['diagnosis']=np.where(meta.index.str.startswith('IPF'),'IPF','Control')
d=pd.read_csv(f'{RAW}/GSE301181_raw_counts_All_Samples.txt.gz',sep='\t')
d['Gene_ID']=d.Gene_ID.astype(str); d=d.set_index('Gene_ID')
c=d[meta.index].T
symmap=dict(zip(d.index,d.Gene_Symbol.astype(str))); symmap={g:s for g,s in symmap.items() if s in CONTROLS}
run_deseq('GSE301181_fibroblast_IPF_vs_Control',c,meta[['diagnosis']],'~ diagnosis',['diagnosis','IPF','Control'],symmap)

# GSE185492: cultured fibroblasts from apical and basal regions, 6 IPF vs 6 controls per region.
meta=pd.read_csv(f'{TAB}/GSE185492_samples.tsv',sep='\t').set_index('title')
meta['diagnosis']=np.where(meta.index.str.startswith('IPF'),'IPF','Control')
meta['region']=np.where(meta.index.str.contains('Base'),'basal','apical')
a=pd.read_csv(f'{RAW}/GSE185492_rawcounts_Apex.csv.gz',index_col=0); b=pd.read_csv(f'{RAW}/GSE185492_rawcounts_Base.csv.gz',index_col=0)
c=pd.concat([a,b],axis=1); c.columns=[x.replace('_sorted.bam','') for x in c.columns]; c=c.T.loc[meta.index]
symmap={g:ens_to_symbol.get(g) for g in c.columns}; symmap={g:s for g,s in symmap.items() if s in CONTROLS}
for region in ['apical','basal']:
    m=meta[meta.region==region][['diagnosis']].copy()
    run_deseq(f'GSE185492_fibroblast_{region}_IPF_vs_Control',c,m,'~ diagnosis',['diagnosis','IPF','Control'],symmap)

# GSE199949: paired central/peripheral samples from 13 IPF and 8 donor subjects.
meta=pd.read_csv(f'{TAB}/GSE199949_samples.tsv',sep='\t').set_index('title')
meta['diagnosis']=np.where(meta.characteristics.str.contains('diagnosis: IPF'),'IPF','Control')
meta['site']=np.where(meta.index.str.endswith('P'),'peripheral','central')
meta['subject']=meta.characteristics.str.extract(r'subject: ([^|]+)')[0].str.strip()
d=pd.read_csv(f'{RAW}/GSE199949_raw.counts.txt.gz',sep='\t').set_index('ENS_ID')
c=d[meta.index].T
symmap=dict(zip(d.index,d.Symbol.astype(str))); symmap={g:s for g,s in symmap.items() if s in CONTROLS}
for site in ['central','peripheral']:
    m=meta[meta.site==site][['diagnosis']].copy()
    run_deseq(f'GSE199949_lung_{site}_IPF_vs_Control',c,m,'~ diagnosis',['diagnosis','IPF','Control'],symmap)
for diagnosis in ['IPF','Control']:
    m=meta[meta.diagnosis==diagnosis][['subject','site']].copy()
    m['site']=pd.Categorical(m.site,categories=['central','peripheral'])
    run_deseq(f'GSE199949_{diagnosis}_peripheral_vs_central_paired',c,m,'~ subject + site',['site','peripheral','central'],symmap)

# GSE99621: multiple regions per donor; collapse to donor x appearance pseudobulk.
meta=pd.read_csv(f'{TAB}/GSE99621_samples.tsv',sep='\t')
meta['otb']=meta.description.str.extract(r'(OtB\d+)')[0]
meta['donor']=meta.title.str.extract(r'^(HC\d|IPF\d)')[0]
meta['appearance']=np.where(meta.title.str.contains(r's\d'),'IPF_scar','IPF_normal')
meta.loc[meta.title.str.startswith('HC'),'appearance']='HC'
meta=meta.set_index('otb')
d=pd.read_csv(f'{RAW}/GSE99621_datamatrix.txt.gz',sep='\t').set_index('Symbol')
c=d[meta.index].T
pb=c.groupby([meta.donor,meta.appearance]).sum()
pmeta=pd.DataFrame(index=pb.index); pmeta.index=['__'.join(x) for x in pmeta.index]
pb.index=pmeta.index
pmeta['donor']=[x.split('__')[0] for x in pmeta.index]; pmeta['appearance']=[x.split('__')[1] for x in pmeta.index]
symmap={g:g for g in c.columns if g in CONTROLS}
run_deseq('GSE99621_donor_pseudobulk_IPF_normal_vs_HC',pb,pmeta[['appearance']],'~ appearance',['appearance','IPF_normal','HC'],symmap,fit_type='mean')
run_deseq('GSE99621_donor_pseudobulk_IPF_scar_vs_HC',pb,pmeta[['appearance']],'~ appearance',['appearance','IPF_scar','HC'],symmap,fit_type='mean')
m=pmeta[pmeta.appearance.isin(['IPF_normal','IPF_scar'])].copy(); m['appearance']=pd.Categorical(m.appearance,categories=['IPF_normal','IPF_scar'])
run_deseq('GSE99621_donor_pseudobulk_IPF_scar_vs_normal_paired',pb,m[['donor','appearance']],'~ donor + appearance',['appearance','IPF_scar','IPF_normal'],symmap,fit_type='mean')

# GSE102674: one donor, four replicates, 24 h TGF-beta perturbation with vehicle controls.
meta=pd.read_csv(f'{TAB}/GSE102674_samples.tsv',sep='\t').set_index('geo_accession')
def cond(t):
    if t.startswith('No_treatment'): return 'No_treatment'
    if t.startswith('TGFβ1_+_AZD8055'): return 'TGFb1_AZD8055'
    if t.startswith('TGFβ1_+_rapamycin'): return 'TGFb1_rapamycin'
    if t.startswith('TGFβ1'): return 'TGFb1'
    if t.startswith('AZD8055'): return 'AZD8055'
    return 'rapamycin'
meta['condition']=[cond(x) for x in meta.title]
series={}
for sid in meta.index:
    f=glob.glob(f'{RAW}/GSE102674_extracted/{sid}_*.gz')[0]
    x=pd.read_csv(f,sep='\t',header=None,names=['gene','count'])
    x['gene']=x.gene.astype(str).str.split('.').str[0]
    series[sid]=x.groupby('gene')['count'].sum()
c=pd.DataFrame(series).T.loc[meta.index]
symmap={g:ens_to_symbol.get(g) for g in c.columns}; symmap={g:s for g,s in symmap.items() if s in CONTROLS}
run_deseq('GSE102674_TGFb1_vs_No_treatment',c,meta[['condition']],'~ condition',['condition','TGFb1','No_treatment'],symmap)

# GSE178518: one normal donor, three replicates, 24 h TGF-beta vs media under vehicle A.
meta=pd.read_csv(f'{TAB}/GSE178518_samples.tsv',sep='\t').set_index('title')
meta['stimulation']=meta.characteristics.str.extract(r'stimulation: ([^|]+)')[0].str.strip()
meta['inhibitor']=meta.characteristics.str.extract(r'inhibitor: ([^|]+)')[0].str.strip()
d=pd.read_csv(f'{RAW}/GSE178518_raw_data.txt.gz',sep='\t',index_col=0)
m=meta[(meta.inhibitor=='Vehicle A')&(meta.stimulation.isin(['Media','TGFb']))].copy()
c=d[m.index].T
symmap={g:ens_to_symbol.get(g) for g in c.columns}; symmap={g:s for g,s in symmap.items() if s in CONTROLS}
run_deseq('GSE178518_TGFb_vs_Media_vehicle',c,m[['stimulation']],'~ stimulation',['stimulation','TGFb','Media'],symmap)

# FPKM cohorts: donor-level or sample-level log2(FPKM+1) Welch tests.
# GSE124685 has multiple regions per donor; average log expression within donor.
d=pd.read_csv(f'{RAW}/GSE124685_FPKM_Matrix_84_samples.txt.gz',sep='\t')
row=d[d.gene_short_name=='TNIK'].iloc[0]
meta=pd.read_csv(f'{TAB}/GSE124685_samples.tsv',sep='\t').set_index('geo_accession')
meta['donor']=meta.title.astype(str).str.split('.').str[0]
meta['disease']=np.where(meta.characteristics.str.contains('IPF'),'IPF','Control')
x=pd.Series(row[meta.index].astype(float).values,index=meta.index); x=np.log2(x+1)
donor=x.groupby([meta.donor,meta.disease]).mean().reset_index(name='value')
r=welch(donor.loc[donor.disease=='IPF','value'],donor.loc[donor.disease=='Control','value'])
r.update(label='GSE124685_donor_mean_IPF_vs_Control',method='donor-level mean log2(FPKM+1), Welch t-test'); summary.append(r)
print(json.dumps(r),flush=True)

# GSE83717: six IPF vs five control FFPE lungs, one sample per subject.
d=pd.read_csv(f'{RAW}/GSE83717_FPKMs_pvalue_matrices.txt.gz',sep='\t')
row=d[d.gene=='TNIK'].iloc[0]
meta=pd.read_csv(f'{TAB}/GSE83717_samples.tsv',sep='\t')
meta['sample']=meta.title.str.extract(r'(SL\d+)')[0]; meta['disease']=np.where(meta.title.str.startswith('IPF'),'IPF','Control'); meta=meta.set_index('sample')
x=np.log2(row[meta.index].astype(float)+1)
r=welch(x[meta.disease=='IPF'],x[meta.disease=='Control'])
r.update(label='GSE83717_FFPE_IPF_vs_Control',method='log2(FPKM+1), Welch t-test'); summary.append(r)
print(json.dumps(r),flush=True)

pd.DataFrame(summary).to_csv(f'{TAB}/rnaseq_analysis_summary.tsv',sep='\t',index=False)
json.dump(summary,open(f'{LOG}/rnaseq_analysis_summary.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print('DONE',len(summary))
