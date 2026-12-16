import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr
x=pd.read_csv('/app/analysis/data/GSE161430_Processed_table_TPM.csv.gz')
print(x.shape,x.columns.tolist())
x=x.rename(columns={x.columns[0]:'gene'})
x['gene_upper']=x.gene.astype(str).str.upper()
# Collapse duplicate symbols by mean TPM.
expr=x.groupby('gene_upper').mean(numeric_only=True)
meta=pd.DataFrame({'sample':expr.columns})
meta['condition']=np.where(meta['sample'].str.startswith('Con'),'control','PLX4032')
meta['day']=meta['sample'].str.extract(r'(?:Con|BRAFi)(\d+)')[0].astype(int)
print(meta.to_string(index=False))
# Independent A375 signature mapped by case-insensitive symbol.
gmap=pd.read_csv('/app/analysis/data/ensembl_gene_map.tsv',sep='\t');gmap.columns=['gene_id','gene_name','gene_type']
sig=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_signature.tsv',sep='\t').merge(gmap[['gene_id','gene_name']],on='gene_id',how='left').dropna(subset=['gene_name'])
sig['gene_upper']=sig.gene_name.str.upper()
up=sig.loc[sig.direction=='up','gene_upper'].unique();down=sig.loc[sig.direction=='down','gene_upper'].unique()
up=[g for g in up if g in expr.index];down=[g for g in down if g in expr.index]
print('A375 signature mouse symbols',len(up),len(down))
panel=['DUSP4','DUSP6','DUSP5','SPRY2','SPRY4','ETV4','ETV5','FOSL1','PHLDA1','CCND1']
panel=[g for g in panel if g in expr.index]
log=np.log2(expr+1)
rows=[]
for day in [3,6]:
 c=meta[(meta.condition=='control')&(meta.day==day)]['sample'].tolist();t=meta[(meta.condition=='PLX4032')&(meta.day==day)]['sample'].tolist()
 fc=log[t].mean(axis=1)-log[c].mean(axis=1)
 score_c=log.loc[up,c].mean(axis=0)-log.loc[down,c].mean(axis=0)
 score_t=log.loc[up,t].mean(axis=0)-log.loc[down,t].mean(axis=0)
 # Use the full A375 differential vector for correlation.
 a=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_differential.tsv',sep='\t').merge(gmap[['gene_id','gene_name']],on='gene_id',how='left').dropna(subset=['gene_name'])
 a['gene_upper']=a.gene_name.str.upper();a=a.groupby('gene_upper').log2FC.mean()
 shared=fc.index.intersection(a.index)
 rows.append({'day':day,'n_control':len(c),'n_treated':len(t),'genes_abs_log2FC_ge1':int((fc.abs()>=1).sum()),
              'A375_response_pearson_r':pearsonr(fc.loc[shared],a.loc[shared])[0],
              'A375_response_spearman_rho':spearmanr(fc.loc[shared],a.loc[shared])[0],
              'signature_score_delta':float(score_t.mean()-score_c.mean()),'MAPK_panel_mean_log2FC':float(fc.loc[panel].mean())})
 for g in panel:rows[-1]['MAPK_'+g]=float(fc[g])
res=pd.DataFrame(rows);res.to_csv('/app/analysis/outputs/GSE161430_mouse_tumor_early_PLX4032.tsv',sep='\t',index=False)
print(res.to_string(index=False))
