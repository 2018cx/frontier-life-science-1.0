from pathlib import Path
import hashlib,json,pandas as pd,sys
root=Path('/app/data')
files=['GSE106241/GSE106241_series_matrix.txt.gz','GSE106241/Data_matrix_full.csv.gz','GPL24170_full.soft','GSE29652/GSE29652_series_matrix.txt.gz','GSE138852/GSE138852_counts.csv.gz','GSE138852/GSE138852_covariates.csv.gz','GSE13214/GSE13214_series_matrix.txt.gz','GSE97460/GSE97460_PF003.cts.txt.gz','GSE97460/GSE97460_FR.cts.txt.gz','GSE97460/U87PS1A.cts.txt.gz','GSE97460/GSE97460_U87PS1B.cts.txt.gz','GSE59340/GSE59340_series_matrix.txt.gz','GSE59342/GSE59342_series_matrix.txt.gz','crizotinib.sdf','uniprot_gls.json']
out=[]
for rel in files:
 p=root/rel
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(2**20),b''): h.update(chunk)
 out.append(dict(input=rel,bytes=p.stat().st_size,sha256=h.hexdigest()))
pd.DataFrame(out).to_csv('/app/analysis/outputs/input_manifest.tsv',sep='\t',index=False)
print(pd.DataFrame(out).to_string(index=False))
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
for acc in ['GSE106241','GSE29652','GSE13214']:
 x,m=read_matrix(root/acc/f'{acc}_series_matrix.txt.gz')
 print(acc, 'array_shape',x.shape,'metadata_shape',m.shape)
 if acc=='GSE106241':
  print('Braak_counts',m['braak stage'].value_counts().sort_index().to_dict(),'age_missing',m.age.isna().sum(),'sex_missing',m['sex (1= female, 2= male)'].isna().sum(),'rna_quality_missing',m['rna quality'].isna().sum())
