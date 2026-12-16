import gzip, pandas as pd, numpy as np

def parse(path):
    meta={}; samples=[]; table_start=None
    with gzip.open(path,'rt',errors='replace') as f:
        lines=f.readlines()
    for i,line in enumerate(lines):
        if line.startswith('!Sample_geo_accession'):
            samples=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
            meta['gsm']=samples
        elif line.startswith('!Sample_title'):
            meta['title']=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1'):
            vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
            key=vals[0].split(':')[0] if vals and ':' in vals[0] else f'char{len(meta)}'
            meta[key]=[v.split(': ',1)[1] if ': ' in v else v for v in vals]
        elif line.startswith('!series_matrix_table_begin'):
            table_start=i+1; break
    dfmeta=pd.DataFrame({k:v for k,v in meta.items() if len(v)==len(samples)})
    if 'gsm' in dfmeta: dfmeta=dfmeta.set_index('gsm')
    from io import StringIO
    table=''.join(lines[table_start:])
    expr=pd.read_csv(StringIO(table),sep='\t',index_col=0,low_memory=False)
    expr=expr.loc[~expr.index.astype(str).str.startswith('!')].copy()
    expr.columns=[c.strip('"') for c in expr.columns]
    expr.index=expr.index.astype(str)
    return dfmeta,expr
