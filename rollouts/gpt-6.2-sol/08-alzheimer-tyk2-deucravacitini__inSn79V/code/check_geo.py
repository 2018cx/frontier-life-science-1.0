import concurrent.futures as cf, gzip, requests, io, pandas as pd
b='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/'
urls=[b+'suppl/GSE352490_panel_feature_annotation.csv.gz?raw=1',b+'soft/GSE352490_family.soft.gz?raw=1','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10157443&targ=self&form=text&view=full','https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE352490&format=file&file=GSE352490%5Fpanel%5Ffeature%5Fannotation%2Ecsv%2Egz','https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSM10157443&format=file&file=GSM10157443%5FSD005%5F17%5Fcell%5Ffeature%5Fmatrix%2Eh5']
def f(u):
 try:
  r=requests.get(u,timeout=15); print(r.status_code,len(r.content),r.url,flush=True)
  if not r.ok:return
  if r.content.startswith(b'\x1f\x8b'):
   t=gzip.decompress(r.content).decode()
   if 'panel' in u:
    df=pd.read_csv(io.StringIO(t)); print(df.shape,df.columns.tolist(),df.head(3).to_string(index=False)); open('data/spatial_panel.csv','w').write(t)
   else: print('\n'.join(x for x in t.splitlines() if x.startswith(('!Sample_characteristics_','!Sample_title','^SAMPLE')))[:5000])
  elif 'query' in u: print('\n'.join(x for x in r.text.splitlines() if x.startswith(('!Sample_characteristics_','!Sample_title','^SAMPLE')))[:5000])
 except Exception as e: print(e,flush=True)
with cf.ThreadPoolExecutor() as ex: list(ex.map(f,urls))
