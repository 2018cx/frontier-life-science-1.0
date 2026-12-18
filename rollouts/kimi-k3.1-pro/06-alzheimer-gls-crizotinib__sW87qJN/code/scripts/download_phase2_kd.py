import requests,pandas as pd,os,concurrent.futures
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/'
files=['GSE70138_Broad_LINCS_inst_info_2017-03-06.txt.gz','GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz','GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz','GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz']
os.makedirs('/app/data/GSE70138',exist_ok=True)
def dl(f):
 r=requests.get(base+f,timeout=300);r.raise_for_status();open('/app/data/GSE70138/'+f,'wb').write(r.content);print(f,len(r.content),flush=True)
with concurrent.futures.ContextManager if False else __import__('contextlib').nullcontext() as _:
 for f in files:dl(f)
for f in files:
 d=pd.read_csv('/app/data/GSE70138/'+f,sep='\t');print(f,d.shape,list(d.columns))
 for term in ['crizotinib','GLS']:
  match=d[d.astype(str).apply(lambda x:x.str.fullmatch(term,case=False).any(),axis=1) if f.endswith('inst_info_2017-03-06.txt.gz') else d.astype(str).apply(lambda x:x.str.contains(term,case=False).any(),axis=1)]
  if len(match):print(term,'n',len(match));print(match.head(40).to_string(index=False))
