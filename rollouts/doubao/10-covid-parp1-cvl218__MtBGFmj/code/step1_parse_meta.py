import gzip, re, json
import pandas as pd

def parse_series_matrix(path):
    rows = {}
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('!'):
                key, _, rest = line.rstrip('\n').partition('\t')
                vals = [v.strip('"') for v in rest.split('\t')]
                rows.setdefault(key, []).append(vals)
    gsm = rows['!Sample_geo_accession'][0]
    titles = rows['!Sample_title'][0]
    chars = {}
    for vec in rows.get('!Sample_characteristics_ch1', []):
        keys = {v.split(':',1)[0].strip() for v in vec if ':' in v}
        key = list(keys)[0] if len(keys)==1 else vec[0].split(':',1)[0].strip()
        chars[key] = [v.split(':',1)[1].strip() if ':' in v else v for v in vec]
    meta = pd.DataFrame(chars, index=gsm)
    meta.insert(0,'title',titles)
    return meta

for gse in ['GSE157103','GSE171110','GSE152418','GSE152075']:
    meta = parse_series_matrix(f'geo/{gse}_series_matrix.txt.gz')
    print('='*20, gse, meta.shape)
    print(meta.columns.tolist())
    for c in meta.columns:
        if c=='title': continue
        print(' ', c, '->', dict(meta[c].value_counts().head(8)))
    meta.to_csv(f'out/{gse}_meta.csv')
