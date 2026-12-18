import gzip,re,csv,numpy as np,pandas as pd
from scipy import stats
from scipy.stats import ttest_rel,ttest_ind,mannwhitneyu,wilcoxon
RAW='/app/analysis/raw_api/'
OUT='/app/analysis/tables/'
def read_series(fn):
    meta={}; rows=[]; in_data=False
    with gzip.open(RAW+fn,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                in_data=True; header=f.readline().rstrip('\n').split('\t'); continue
            if in_data:
                if line.startswith('!series_matrix_table_end'): break
                parts=line.rstrip('\n').split('\t')
                rows.append(parts)
            elif line.startswith('!Sample_'):
                k=line.split('\t')[0]; vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
                meta.setdefault(k,[]).append(vals)
    data=pd.DataFrame(rows,columns=header)
    data=data.set_index('ID_REF')
    for c in data.columns:
        data[c]=pd.to_numeric(data[c],errors='coerce')
    return meta,data

# GSE34499
meta,d=read_series('GSE34499_matrix.txt.gz')
titles=meta['!Sample_title'][0]
print('GSE34499 shape',d.shape,'samples',len(titles))
print(titles)
# find probe BUB1 and perhaps BUB1B
for probe in d.index:
    # print target probes? no annotation not present
    pass
# assume platform GPL1708 row id is probe; use known probe? get annotation via GEO?
print('IDs sample',d.index[:10].tolist())
