"""Fetch GEO sample metadata (not literature conclusions) for selected series."""
import netutil, requests, re, sys, json, os
import pandas as pd
OUT='/app/data'
for acc in sys.argv[1:]:
    txt=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=full',timeout=300).text
    rows=[]
    for b in txt.split('^SAMPLE = ')[1:]:
        d={}
        for line in b.splitlines():
            if line.startswith('!Sample_geo_accession = '): d['gsm']=line.split('=',1)[1].strip()
            elif line.startswith('!Sample_title = '): d['title']=line.split('=',1)[1].strip()
            elif line.startswith('!Sample_source_name_ch1 = '): d['source']=line.split('=',1)[1].strip()
            elif line.startswith('!Sample_characteristics_ch1 = '):
                v=line.split('=',1)[1].strip()
                if ':' in v:
                    k,val=v.split(':',1); d[k.strip().lower().replace(' ','_')]=val.strip()
            elif line.startswith('!Sample_description = '): d.setdefault('description',line.split('=',1)[1].strip())
        rows.append(d)
    df=pd.DataFrame(rows)
    df.to_csv(f'{OUT}/{acc}_sample_metadata.tsv',sep='\t',index=False)
    print(acc,df.shape,df.columns.tolist())
    print(df.head(3).to_string(index=False))
