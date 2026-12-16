import numpy as np,pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
f='/app/analysis/data/GSE190071_Normalized_readcount_matrix.txt.gz'
x=pd.read_csv(f,sep='\t')
x=x.rename(columns={x.columns[0]:'label'})
vem=[c for c in x.columns if c.startswith('24hrVem_Total_')]
dmso=[c for c in x.columns if c.startswith('DMSO_Total_')]
print('A375 columns',vem,dmso)
y=x[vem+dmso].apply(pd.to_numeric,errors='coerce')
ok=y.notna().all(axis=1)
x=x[ok].copy();y=y[ok]
x['mean_vem']=y[vem].mean(axis=1);x['mean_dmso']=y[dmso].mean(axis=1)
x['log2FC']=x.mean_vem-x.mean_dmso
x['pvalue']=ttest_ind(y[vem],y[dmso],axis=1,equal_var=False).pvalue
x['padj']=multipletests(x.pvalue,method='fdr_bh')[1]
# Map the archive's concatenated gene labels to Ensembl IDs. Keep only unambiguous exact-symbol matches.
gmap=pd.read_csv('/app/analysis/data/ensembl_gene_map.tsv',sep='\t')
gmap.columns=['gene_id','gene_name','gene_type']
sym2id={}
for _,r in gmap.iterrows():
    if isinstance(r.gene_name,str) and r.gene_name not in sym2id:sym2id[r.gene_name]=r.gene_id
rows=[]
for _,r in x.iterrows():
    label=str(r.label)
    tokens=[label]+label.split('_')
    ids=[]
    for t in tokens:
        if t in sym2id and sym2id[t] not in ids:ids.append(sym2id[t])
    if len(ids)==1:
        rr=r.to_dict();rr['gene_id']=ids[0];rr['mapped_symbol']=next(t for t in tokens if t in sym2id);rows.append(rr)
z=pd.DataFrame(rows)
z=z.sort_values('pvalue').drop_duplicates('gene_id')
z.to_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_differential.tsv',sep='\t',index=False)
print('genes tested',len(x),'unambiguously mapped',len(z),'padj<0.05',int((z.padj<.05).sum()),'padj<.05 & |log2FC|>=1',int(((z.padj<.05)&(z.log2FC.abs()>=1)).sum()))
# Prespecified signature: 100 induced and 100 repressed genes ranked by effect among expressed genes.
expr=z[(z.mean_vem>=5)|(z.mean_dmso>=5)].copy()
up=expr.sort_values('log2FC',ascending=False).head(100).assign(direction='up')
down=expr.sort_values('log2FC',ascending=True).head(100).assign(direction='down')
sig=pd.concat([up,down]).sort_values('log2FC',ascending=False)
sig.to_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_signature.tsv',sep='\t',index=False)
print('signature',len(sig),'up',len(up),'down',len(down),'min abs effect',sig.log2FC.abs().min(),'max padj',sig.padj.max())
print(sig[['gene_id','mapped_symbol','mean_vem','mean_dmso','log2FC','pvalue','padj','direction']].head(20).to_string(index=False))
print(sig[['gene_id','mapped_symbol','mean_vem','mean_dmso','log2FC','pvalue','padj','direction']].tail(20).to_string(index=False))
