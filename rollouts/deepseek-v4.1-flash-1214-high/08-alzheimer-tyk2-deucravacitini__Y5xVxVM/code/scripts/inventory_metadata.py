import gzip,pandas as pd,glob
# GEO series-matrix characteristics fields for candidate AD cohort and LATE cohort.
for p in ['/app/analysis/disease/GSE84422-GPL570_series_matrix.txt.gz','/app/analysis/disease/GSE352490_series_matrix.txt.gz']:
 print('\n',p)
 keys=set()
 with gzip.open(p,'rt') as f:
  for line in f:
   if line.startswith('!Sample_characteristics_ch1'):
    for x in line.rstrip().split('\t')[1:]:
     if ':' in x.strip('"'): keys.add(x.strip('"').split(':',1)[0].strip())
 print(sorted(keys))
# Cell metadata columns and explicit donor-level AD/LATE/clinical diagnosis fields if present.
cols=pd.read_csv(glob.glob('/app/analysis/disease/late/*cell_metadata.csv.gz')[0],nrows=1).columns.tolist()
print('\nLATE cell metadata columns',cols)
print('AD-diagnosis-like columns',[x for x in cols if any(k in x.lower() for k in ['alzheimer','diagnos','clinical','amyloid','braak','thal','late'])])
