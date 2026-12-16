import requests,concurrent.futures
paths={
'raw216':'GSE216nnn/GSE216458/suppl/GSE216458_IL23R_rawcount_matrix.csv.gz',
'norm216':'GSE216nnn/GSE216458/suppl/GSE216458_IL23R_normalized_count_matrix.csv.gz',
'airway':'GSE146nnn/GSE146102/suppl/GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz',
'neut':'GSE146nnn/GSE146103/suppl/GSE146103_Table_Normalized_counts_RN19132_NPh.txt.gz'}
urls=[]
for k,v in paths.items():
 urls.extend([(k,'https://ftp.ncbi.nlm.nih.gov/geo/series/'+v,None),(k,'https://www.ncbi.nlm.nih.gov/geo/download/',{'acc':v.split('/')[1],'format':'file','file':v.split('/')[-1]})])
def f(item):
 k,u,p=item
 try:
  r=requests.get(u,params=p,timeout=23); print(k,r.url,r.status_code,len(r.content),r.content[:20],flush=True)
  if r.ok and r.content[:2]==b'\x1f\x8b':open(k+'.gz','wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as x:list(x.map(f,urls))
