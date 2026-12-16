import os,gzip,json
import pandas as pd
meta=pd.read_json('/app/analysis/outputs/GSE188469_sample_metadata.json')
root='/app/analysis/data/GSE188469_RAW'
parts=[]
for _,r in meta.iterrows():
    f=os.path.join(root,r.file_name)
    if not os.path.exists(f): raise FileNotFoundError(f)
    x=pd.read_csv(f,sep='\t',header=None,names=['gene_id','unstranded','stranded1','stranded2'])
    x=x[~x.gene_id.str.startswith('N_')].set_index('gene_id')
    parts.append(x['unstranded'].rename(r.gsm))
counts=pd.concat(parts,axis=1).fillna(0).astype(int)
counts.index.name='gene_id'
counts.to_pickle('/app/analysis/outputs/GSE188469_counts.pkl')
counts.to_csv('/app/analysis/data/GSE188469_unstranded_counts.tsv.gz',sep='\t',compression='gzip')
print('counts',counts.shape,'genes',len(counts),'samples',counts.shape[1])
print('library sizes',counts.sum().describe().to_string())
print('zero fraction',float((counts==0).to_numpy().mean()))
# Map Ensembl IDs to symbols using Ensembl BioMart.
gmap=pd.read_csv('/app/analysis/data/ensembl_gene_map.tsv',sep='\t')
gmap.columns=['gene_id','gene_name','gene_type']
gmap=gmap.drop_duplicates('gene_id').set_index('gene_id')
mapped=gmap.reindex(counts.index)
print('mapped gene names',int(mapped.gene_name.notna().sum()),'of',len(mapped),'unique symbols',mapped.gene_name.nunique())
mapped.to_csv('/app/analysis/outputs/GSE188469_gene_annotation.tsv',sep='\t')
