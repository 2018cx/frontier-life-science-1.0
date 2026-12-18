import duckdb
url='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000015/QTD000261/QTD000261.all.parquet'
con=duckdb.connect()
q="""COPY (SELECT * FROM read_parquet(?) WHERE molecular_trait_id='ENSG00000140675') TO '/app/analysis/out/gtex_v10_kidney_SLC5A2_eqtl.parquet' (FORMAT PARQUET)"""
con.execute(q,[url])
d=con.execute("select count(*) n, min(position) minpos, max(position) maxpos, min(pvalue) minp, count(distinct variant) nvar from read_parquet('/app/analysis/out/gtex_v10_kidney_SLC5A2_eqtl.parquet')").fetchone()
print(d)
