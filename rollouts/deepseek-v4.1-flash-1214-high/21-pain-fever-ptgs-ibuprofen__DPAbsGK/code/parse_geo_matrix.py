import gzip, pandas as pd, numpy as np, re, sys
from scipy import stats

def load_matrix(path):
    opener=gzip.open if path.endswith('.gz') else open
    meta={}; rows=[]; cols=None; in_table=False
    with opener(path,'rt',errors='ignore') as f:
        for line in f:
            line=line.rstrip('\n\r')
            if line.startswith('!Sample_geo_accession') or line.startswith('!Sample_title') or line.startswith('!Sample_source_name_ch1') or line.startswith('!Sample_characteristics_ch1'):
                vals=line.split('\t')[1:]
                meta.setdefault(line.split('\t')[0],[]).append([v.strip('"') for v in vals])
            if line.startswith('!series_matrix_table_begin'):
                in_table=True; continue
            if line.startswith('!series_matrix_table_end'):
                in_table=False; continue
            if in_table:
                x=line.strip('"').split('\t')
                if cols is None: cols=x
                else: rows.append(x)
    df=pd.DataFrame(rows,columns=[c.strip('"') for c in cols]).set_index(cols[0].strip('"'))
    df=df.apply(pd.to_numeric,errors='coerce')
    return df,meta

def parse_platform(path):
    probes=[]; in_table=False; header=None
    with open(path,errors='ignore') as f:
        for line in f:
            if line.startswith('!platform_table_begin'): in_table=True; continue
            if line.startswith('!platform_table_end') or line.startswith('!platform_table_end'): break
            if in_table:
                x=line.rstrip('\n').split('\t')
                if header is None: header=x
                else: probes.append(x)
    return pd.DataFrame(probes,columns=header)

def find_probes(pf,gene):
    # gene symbol in any annotation column
    m=pd.Series(False,index=pf.index)
    for c in pf.columns:
        if c in ('ID',): continue
        m |= pf[c].astype(str).str.contains(rf'(?<![A-Za-z0-9]){re.escape(gene)}(?![A-Za-z0-9])',regex=True,na=False)
    return pf[m]

if __name__=='__main__':
    pass
