"""Parse GEO platform tables and extract probe-to-gene mappings."""
import io
import pandas as pd

def read_platform(path):
    lines=[]; inside=False
    with open(path,errors='replace') as h:
        for line in h:
            line=line.rstrip('\r\n')
            if line=='!platform_table_begin': inside=True; continue
            if line=='!platform_table_end': break
            if inside: lines.append(line)
    return pd.read_csv(io.StringIO('\n'.join(lines)),sep='\t',dtype=str,low_memory=False)

def symbol_mask(df, symbols):
    symbols=set(symbols)
    masks=[]
    for col in ['Gene Symbol','GENE_SYMBOL','Gene symbol']:
        if col in df:
            masks.append(df[col].fillna('').str.split(r'\s*///\s*').apply(lambda xs:any(x in symbols for x in xs)))
    for col in ['ENTREZ_GENE_ID','Entrez Gene','GENE','SPOT_ID']:
        if col in df:
            masks.append(df[col].fillna('').str.split(r'\s*///\s*').apply(lambda xs:any(x in {'4842','4843','4846'} for x in xs)))
    out=None
    for m in masks: out=m if out is None else (out|m)
    return out if out is not None else pd.Series(False,index=df.index)

if __name__=='__main__':
    import sys
    for p in sys.argv[1:]:
        df=read_platform(p); m=symbol_mask(df,{'NOS1','NOS2','NOS3'})
        print('\n',p,df.shape)
        cols=[c for c in ['ID','SPOT_ID','Gene Symbol','GENE_SYMBOL','ENTREZ_GENE_ID','Entrez Gene','GENE','Description','Gene Title','GENE_NAME'] if c in df]
        print(df.loc[m,cols].to_string(index=False))
