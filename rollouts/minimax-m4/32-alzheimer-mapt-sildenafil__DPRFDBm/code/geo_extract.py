import sys,re,pandas as pd
sys.path.insert(0,'/app/analysis')
from geo_meta import sample_table

def clean(df):
    out=pd.DataFrame()
    out['gsm']=df['!Sample_geo_accession']
    out['title']=df['!Sample_title']
    out['source']=df.get('!Sample_source_name_ch1','')
    out['description']=df.get('!Sample_description','')
    for c in df.columns:
        if c.startswith('!Sample_characteristics_ch1'):
            vals=df[c].fillna('').astype(str)
            for i,v in vals.items():
                if ':' in v:
                    k,val=v.split(':',1); k=k.strip().lower().replace(' ','_'); val=val.strip()
                    if k not in out.columns: out[k]=''
                    out.loc[i,k]=val
    return out

if __name__=='__main__':
    for p in sys.argv[1:]:
        d=clean(sample_table(p)); print('\n###',p,d.shape); print(d.to_string(index=False,max_rows=200))
