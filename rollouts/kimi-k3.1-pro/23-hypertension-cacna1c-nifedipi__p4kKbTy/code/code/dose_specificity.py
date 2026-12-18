import pandas as pd,gzip
with gzip.open('analysis/data/GSE270406_counts.csv.gz','rt') as f:d=pd.read_csv(f)
# Check exact sample-group replication without assuming lineage from well IDs.
g=['CNN1','NRAP','SYNPO2L','ACTC1','ACTA1','MYL9','RRAD','CACNA1C','CACNA1D','CACNA1B','CACNA1F']
cols=[c for c in d.columns if c.startswith(('DMSO','Nifedipine'))]
print(d[d.gene_symbol.isin(g)][['gene_symbol']+cols].to_string(index=False))
