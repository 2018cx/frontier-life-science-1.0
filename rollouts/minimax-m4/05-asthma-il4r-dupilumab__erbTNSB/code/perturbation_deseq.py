#!/usr/bin/env python3
"""Differential expression from raw GEO counts for IL-4/IL-13 and IL-4Ra blockade."""
import re, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
ROOT=Path('/app'); RAW=ROOT/'data/raw'; OUT=ROOT/'analysis/tables'; OUT.mkdir(parents=True,exist_ok=True)

def run_deseq(counts,meta,design,contrasts,prefix,n_cpus=4):
    counts=counts.loc[meta.index]
    keep=counts.sum(axis=0)>=10
    counts=counts.loc[:,keep].astype(int)
    dds=DeseqDataSet(counts=counts,metadata=meta,design=design,n_cpus=n_cpus,quiet=True,refit_cooks=True)
    dds.deseq2()
    out={}
    for name,(factor,a,b) in contrasts.items():
        st=DeseqStats(dds,contrast=[factor,a,b],alpha=0.05,n_cpus=n_cpus,quiet=True)
        st.summary()
        r=st.results_df.copy(); r.index.name='gene'; r['contrast']=name
        r.to_csv(OUT/f'{prefix}_{name}_DESeq2.csv')
        out[name]=r
    return dds,out

# ---------------- GSE140900 human mast cells ----------------
base=RAW/'GSE140900'
meta=pd.read_csv(base/'GSE140900-GPL11154_series_matrix_samples.tsv',sep='\t')
meta['sample_key']=meta.sample_key.astype(str)
meta['condition']=meta.characteristics_ch1_2.str.replace('treatment: ','',regex=False)
meta=meta.set_index('sample_key')
cnt=pd.read_csv(base/'GSE140900_counts_2.txt.gz',sep='\t',index_col=0)
# Two Excel-mangled date-like symbols (MAR1/MAR2) occur twice; sum their raw counts.
cnt=cnt.groupby(level=0).sum()
# count columns embed the sample key
colmap={}
for c in cnt.columns:
    m=re.search(r'\.(\d+)\.S',c)
    if not m: raise ValueError(c)
    colmap[c]=m.group(1)
cnt=cnt.rename(columns=colmap).T
cnt.index=cnt.index.astype(str)
human_meta=meta.loc[cnt.index,['condition']].copy()
human_contrasts={
 'IL4_vs_no_treatment':('condition','IL4','no treatment'),
 'IL13_vs_no_treatment':('condition','IL13','no treatment'),
 'IL4_plus_activation_vs_activation':('condition','IL4 + (Fel d 1 IgE + Fel d 1)','(Fel d 1 IgE + Fel d 1)'),
 'IL13_plus_activation_vs_activation':('condition','IL-13 + (Fel d 1 IgE + Fel d 1)','(Fel d 1 IgE + Fel d 1)'),
}
dds_h,hres=run_deseq(cnt,human_meta,'~condition',human_contrasts,'GSE140900_human_mast')
# concordance of cytokine effects in each activation context
rows=[]
for context,(a,b) in {'unactivated':('IL4_vs_no_treatment','IL13_vs_no_treatment'),
                      'activated':('IL4_plus_activation_vs_activation','IL13_plus_activation_vs_activation')}.items():
    x=hres[a][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'IL4_log2FC','padj':'IL4_padj'})
    y=hres[b][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'IL13_log2FC','padj':'IL13_padj'})
    z=x.join(y,how='inner').dropna()
    sig=z[(z.IL4_padj<0.05)&(z.IL13_padj<0.05)]
    rows.append({'context':context,'genes_tested':len(z),'pearson_r_all_log2FC':z.IL4_log2FC.corr(z.IL13_log2FC),
                 'IL4_DEG_padj05_absLFC1':int(((x.IL4_padj<0.05)&(x.IL4_log2FC.abs()>1)).sum()),
                 'IL13_DEG_padj05_absLFC1':int(((y.IL13_padj<0.05)&(y.IL13_log2FC.abs()>1)).sum()),
                 'shared_DEG_padj05_absLFC1':int(((sig.IL4_log2FC.abs()>1)&(sig.IL13_log2FC.abs()>1)).sum()),
                 'shared_DEG_same_direction':int((np.sign(sig.IL4_log2FC)==np.sign(sig.IL13_log2FC)).sum()),
                 'shared_DEG_opposite_direction':int((np.sign(sig.IL4_log2FC)!=np.sign(sig.IL13_log2FC)).sum())})
pd.DataFrame(rows).to_csv(OUT/'GSE140900_human_IL4_IL13_concordance.csv',index=False)

# ---------------- GSE140900 mouse lung ----------------
meta=pd.read_csv(base/'GSE140900-GPL13112_series_matrix_samples.tsv',sep='\t')
meta['sample_key']=meta.sample_key.astype(str)
meta['group']=meta.characteristics_ch1_4.str.replace('antibody: ','',regex=False)
meta['batch']=meta.sample_key.str[:3]
meta=meta.set_index('sample_key')
cnt=pd.read_csv(base/'GSE140900_counts_1.txt.gz',sep='\t',index_col=0)
colmap={}
for c in cnt.columns:
    m=re.search(r'\.(\d{6})\.',c)
    # The supplementary count file contains 27 samples absent from GEO metadata;
    # retain only the 89 samples with public sample annotations.
    if m and m.group(1) in meta.index: colmap[c]=m.group(1)
cnt=cnt[list(colmap)].rename(columns=colmap).T
cnt.index=cnt.index.astype(str)
mouse_meta=meta.loc[cnt.index,['group','batch']].copy()
mouse_contrasts={
 'HDM_noAb_vs_saline':('group','no Ab','Saline (no HDM)'),
 'IL4RaAb_vs_control_hIgG':('group','IL4Ra Ab','control hIgG'),
 'IL4Ab_vs_control_mIgG':('group','IL4 Ab','control mIgG'),
 'IL13trap_vs_control_mIgG':('group','mIL13Ra2-Fc','control mIgG'),
}
dds_m,mres=run_deseq(cnt,mouse_meta,'~batch + group',mouse_contrasts,'GSE140900_mouse_lung')
# map Entrez IDs to symbols
info=pd.read_csv(RAW/'Mus_musculus.gene_info.gz',sep='\t',dtype={'GeneID':str})
sym=dict(zip(info.GeneID,info.Symbol))
for r in mres.values():
    r.insert(0,'symbol',[sym.get(str(i),str(i)) for i in r.index])
    r.to_csv(OUT/f'GSE140900_mouse_lung_{r.contrast.iloc[0]}_DESeq2.csv')
# HDM signature reversal by each blockade
h=mres['HDM_noAb_vs_saline'][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'HDM_log2FC','padj':'HDM_padj'})
rev=[]
for name in ['IL4RaAb_vs_control_hIgG','IL4Ab_vs_control_mIgG','IL13trap_vs_control_mIgG']:
    b=mres[name][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'block_log2FC','padj':'block_padj'})
    z=h.join(b,how='inner').dropna()
    induced=z[(z.HDM_padj<0.05)&(z.HDM_log2FC>1)]
    repressed=z[(z.HDM_padj<0.05)&(z.HDM_log2FC<-1)]
    sig_induced=induced[induced.block_padj<0.05]
    rev.append({'blockade':name,'HDM_induced_genes':len(induced),
                'induced_genes_reversed_log2FC_lt_0':int((induced.block_log2FC<0).sum()),
                'fraction_induced_reversed':float((induced.block_log2FC<0).mean()),
                'induced_genes_significantly_repressed':int((sig_induced.block_log2FC<0).sum()),
                'fraction_induced_significantly_repressed':float((sig_induced.block_log2FC<0).mean()) if len(sig_induced) else None,
                'HDM_repressed_genes':len(repressed),
                'repressed_genes_restored_log2FC_gt_0':int((repressed.block_log2FC>0).sum()),
                'pearson_r_HDM_vs_blockade_all_genes':float(z.HDM_log2FC.corr(z.block_log2FC))})
pd.DataFrame(rev).to_csv(OUT/'GSE140900_mouse_HDM_signature_reversal.csv',index=False)
# key genes, selected before looking at results based on established T2 biology
keys=['Il4ra','Il13ra1','Il13ra2','Il4','Il13','Ccl11','Ccl17','Ccl22','Muc5ac','Clca1','Postn','Ear1','Ear2','Prg2','Epx','Stat6','Arg1','Chil3']
keyrows=[]
for name,r in mres.items():
    x=r[r.symbol.str.lower().isin([k.lower() for k in keys])]
    for _,q in x.iterrows():
        keyrows.append({'contrast':name,'symbol':q.symbol,'baseMean':q.baseMean,'log2FoldChange':q.log2FoldChange,
                        'lfcSE':q.lfcSE,'pvalue':q.pvalue,'padj':q.padj})
pd.DataFrame(keyrows).to_csv(OUT/'GSE140900_mouse_key_T2_genes.csv',index=False)

# ---------------- GSE113185 human bronchial epithelial cells ----------------
base=RAW/'GSE113185'
cnt=pd.read_csv(base/'GSE113185_Study1_combined.counts.txt.gz',sep=r'\s+',index_col=0)
# header is condition + replicate; normalize to GEO sample title
new=[]
for c in cnt.columns:
    m=re.match(r'Episign_(.+)_(A|B|C)_KT',c)
    if not m: raise ValueError(c)
    new.append(f'{m.group(1)}_{m.group(2)}')
cnt=cnt.T;cnt.index=new
meta=pd.DataFrame(index=cnt.index)
meta['condition']=[i.rsplit('_',1)[0] for i in meta.index]
epi_contrasts={
 'IL4_IL13_vs_NS':('condition','IL4IL13','NS'),
 'IL6_vs_NS':('condition','IL6','NS'),
 'IL6_sIL6R_vs_NS':('condition','IL6sIL6R','NS'),
}
dds_e,eres=run_deseq(cnt,meta,'~condition',epi_contrasts,'GSE113185_HBEC')
# compare IL4/13 response to IL-6 trans-signaling response
x=eres['IL4_IL13_vs_NS'][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'IL4_IL13_log2FC','padj':'IL4_IL13_padj'})
rows=[]
for name in ['IL6_vs_NS','IL6_sIL6R_vs_NS']:
    y=eres[name][['log2FoldChange','padj']].rename(columns={'log2FoldChange':'control_log2FC','padj':'control_padj'})
    z=x.join(y,how='inner').dropna()
    a=z[(z.IL4_IL13_padj<0.05)&(z.IL4_IL13_log2FC.abs()>1)]
    b=z[(z.control_padj<0.05)&(z.control_log2FC.abs()>1)]
    both=z[(z.IL4_IL13_padj<0.05)&(z.control_padj<0.05)&(z.IL4_IL13_log2FC.abs()>1)&(z.control_log2FC.abs()>1)]
    rows.append({'comparison':f'IL4_IL13_vs_{name}','genes_tested':len(z),
                 'IL4_IL13_DEG':len(a),'control_DEG':len(b),'shared_DEG':len(both),
                 'jaccard_DEG':len(set(a.index)&set(b.index))/len(set(a.index)|set(b.index)),
                 'pearson_r_all_log2FC':z.IL4_IL13_log2FC.corr(z.control_log2FC),
                 'shared_same_direction':int((np.sign(both.IL4_IL13_log2FC)==np.sign(both.control_log2FC)).sum()),
                 'shared_opposite_direction':int((np.sign(both.IL4_IL13_log2FC)!=np.sign(both.control_log2FC)).sum())})
pd.DataFrame(rows).to_csv(OUT/'GSE113185_HBEC_IL4IL13_vs_IL6_specificity.csv',index=False)
print('DONE')
for f in sorted(OUT.glob('GSE*.csv')): print(f.name)
