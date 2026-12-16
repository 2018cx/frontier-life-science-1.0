import sys, os, re
sys.path.insert(0,'/app/analysis/scripts')
from geo_matrix import read_series_matrix
from platform_map import read_platform
import pandas as pd, numpy as np
ROOT='/app/data/raw/geo'
DATASETS={
'GSE4302':('GPL570','char_sample_type'),
'GSE67472':('GPL16311','char_disease_state'),
'GSE64913':('GPL570','char_diagnosis'),
'GSE63142':('GPL6480','char_individual'),
'GSE67940':('GPL6480','char_group'),
'GSE130499':('GPL4133','char_condition'),
'GSE69683':('GPL13158','char_cohort'),
'GSE76262':('GPL13158',None),
'GSE13785-GPL570':('GPL570',None),
'GSE13785-GPL96':('GPL96',None),
'GSE115830':('GPL15207','char_treatment'),
'GSE161805':('GPL15207','char_treatment'),
'GSE37058':('GPL10200','char_pathway'),
}
def mappings(gpl):
 p=read_platform(f'{ROOT}/platforms/{gpl}.txt')
 cols={c:None for c in ['Gene Symbol','GENE_SYMBOL']}
 symcol=next((c for c in cols if c in p),None)
 entcol=next((c for c in ['ENTREZ_GENE_ID','Entrez Gene','GENE','SPOT_ID'] if c in p),None)
 out={}
 for gene,ent in [('NOS1','4842'),('NOS2','4843'),('NOS3','4846')]:
  m=pd.Series(False,index=p.index)
  if symcol:m |= p[symcol].fillna('').str.split(r'\s*///\s*').apply(lambda xs:gene in xs)
  if entcol:m |= p[entcol].fillna('').str.split(r'\s*///\s*').apply(lambda xs:ent in xs)
  out[gene]=p.loc[m,'ID'].astype(str).tolist()
 return out
for name,(gpl,groupcol) in DATASETS.items():
 path=f'{ROOT}/{name}_series_matrix.txt.gz'
 if not os.path.exists(path):continue
 meta,s,expr=read_series_matrix(path)
 mp=mappings(gpl)
 print('\n###',name,'samples',len(s),'expr',expr.shape,'group',groupcol)
 if groupcol: print(s[groupcol].value_counts(dropna=False).to_dict())
 else: print(s[['title','source_name_ch1']].head(4).to_string(index=False))
 for gene,ids in mp.items():
  ids=[i for i in ids if i in expr.index]
  if not ids: print(gene,'NO ROWS',mp[gene][:10]);continue
  vals=expr.loc[ids].apply(pd.to_numeric,errors='coerce')
  print(gene,'rows',ids)
  print(vals.median(axis=1).round(3).to_dict())
