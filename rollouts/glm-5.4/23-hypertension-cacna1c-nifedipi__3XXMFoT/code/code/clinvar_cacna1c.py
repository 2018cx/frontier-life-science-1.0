"""ClinVar coding variants (HuggingFaceBio/clinvar-vep coding subset, GRCh38 coordinates (verified: variants fall in the GRCh38, not the GRCh37, CACNA1C window)) inside CACNA1C:
map to codon index of the longest-CDS Ensembl 75 transcript. Labels: 1 = pathogenic/likely pathogenic, 0 = benign/likely benign."""
import pyarrow.parquet as pq, pandas as pd, numpy as np, sqlite3, json
d=pq.read_table('/app/data/raw/clinvar/clinvar_coding.parquet').to_pandas()
c=sqlite3.connect('/app/data/derived/bioconductor/EnsDb.Hsapiens.v86/inst/extdata/EnsDb.Hsapiens.v86.sqlite')
tx=pd.read_sql("select tx_id,tx_seq_start,tx_seq_end,tx_cds_seq_start,tx_cds_seq_end from tx where gene_id=(select gene_id from gene where gene_name='CACNA1C' and gene_biotype='protein_coding' limit 1) and tx_cds_seq_start is not null",c)
tx['cds_len']=tx.tx_cds_seq_end-tx.tx_cds_seq_start+1
ex=pd.read_sql("select t.tx_id,t.exon_idx,e.exon_seq_start,e.exon_seq_end from tx2exon t join exon e on t.exon_id=e.exon_id where t.tx_id in (select tx_id from tx where gene_id=(select gene_id from gene where gene_name='CACNA1C' and gene_biotype='protein_coding' limit 1))",c)
best=tx.sort_values('cds_len',ascending=False).iloc[0]
e=ex[ex.tx_id==best.tx_id].sort_values('exon_idx')
v=d[(d.chrom.astype(str).isin(['12']))&(d.pos>=int(best.tx_cds_seq_start))&(d.pos<=int(best.tx_cds_seq_end))].copy()
def codon(pos):
    acc=0
    for x in e.itertuples():
        s,en=max(x.exon_seq_start,int(best.tx_cds_seq_start)),min(x.exon_seq_end,int(best.tx_cds_seq_end))
        if s>en: continue
        if s<=pos<=en: return (acc+(pos-s))//3+1
        acc+=en-s+1
    return None
v['codon']=v.pos.map(codon)
v=v[v.codon.notna()]
out=v[['chrom','pos','ref','alt','label','codon']].sort_values('codon'); out.to_csv('/app/analysis/tables/clinvar_coding_cacna1c.csv',index=False)
print('transcript used',best.tx_id,'CDS nt',int(best.cds_len))
print('ClinVar coding variants inside CACNA1C CDS/exons:',len(out),' pathogenic:',int(out.label.sum()),' benign:',int((1-out.label).sum()))
print('codon ranges: pathogenic',sorted(out[out.label==1].codon.astype(int).tolist()))
print('codon ranges: benign',sorted(out[out.label==0].codon.astype(int).tolist()))
# gene-level context: number of pathogenic and benign per gene not available (no gene column) -> compare with other long genes by region
print('total coding variants in subset',len(d),'pathogenic',int(d.label.sum()))
