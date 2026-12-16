import gzip, re, pandas as pd

def parse_matrix(path):
    rows=[]
    with gzip.open(path,'rt') as f:
        for line in f:
            if not line.startswith('!'): continue
            key, *rest = line.rstrip('\n').split('\t')
            vals=[]
            for x in rest:
                x=x.strip()
                if len(x)>=2 and x[0]=='"' and x[-1]=='"': x=x[1:-1]
                vals.append(x)
            rows.append((key,vals))
    return rows

def sample_table(path):
    rows=parse_matrix(path)
    keys={}
    for k,v in rows:
        if k.startswith('!Sample_'):
            keys.setdefault(k,[]).append(v)
    n=None
    for k,v in keys.items():
        if n is None: n=len(v[0])
    cols={}
    for k,vs in keys.items():
        # repeated fields are represented as list of rows
        if len(vs)==1:
            cols[k]=vs[0]
        else:
            for j,v in enumerate(vs):
                cols[f'{k}_{j+1}']=v
    # all rows should have n values
    for k,v in list(cols.items()):
        if len(v)!=n: cols[k]=v+['']*(n-len(v))
    df=pd.DataFrame(cols)
    return df

if __name__=='__main__':
    import sys
    for p in sys.argv[1:]:
        d=sample_table(p); print(p,d.shape); print(d.columns.tolist()); print(d.head(3).to_string())
