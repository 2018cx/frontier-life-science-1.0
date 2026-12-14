import duckdb, time, sys
datasets={'blood':'QTD000356','spleen':'QTD000326','skin_sun':'QTD000316'}
con=duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs; SET enable_http_metadata_cache=true;")
for name,qtd in datasets.items():
    url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000015/{qtd}/{qtd}.all.parquet'
    for attempt in range(6):
        try:
            df=con.execute(f"""
                SELECT * FROM '{url}'
                WHERE chromosome='19' AND position BETWEEN 9350528 AND 11380608
                  AND gene_id LIKE 'ENSG00000105397%'
            """).fetchdf()
            break
        except Exception as e:
            print('retry',name,attempt,repr(e)[:120]); time.sleep(3)
    out=f'data/eqtl/gtexv10_{name}_TYK2.tsv'
    df.to_csv(out,sep='\t',index=False)
    print(name,qtd,'rows:',len(df),'min p:',df.pvalue.min() if len(df) else None)
