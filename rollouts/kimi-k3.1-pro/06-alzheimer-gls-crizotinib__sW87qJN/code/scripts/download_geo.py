import requests,sys,os,gzip
base=sys.argv[1]; series=sys.argv[2]
os.makedirs('/app/data/'+series,exist_ok=True)
for path in [f'https://ftp.ncbi.nlm.nih.gov/geo/series/{base}/{series}/matrix/{series}_series_matrix.txt.gz',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{base}/{series}/soft/{series}_family.soft.gz']:
 r=requests.get(path,timeout=300)
 print(r.status_code,len(r.content),path,flush=True)
 if r.status_code==200:
  out='/app/data/'+series+'/'+path.rsplit('/',1)[1]
  open(out,'wb').write(r.content)
  if path.endswith('series_matrix.txt.gz'):
   txt=gzip.decompress(r.content).decode('utf-8',errors='replace')
   for line in txt.splitlines():
    if line.startswith(('!Sample_title','!Sample_geo_accession','!Sample_characteristics_ch','!Sample_source_name_ch1','!Sample_platform_id','!Series_platform_id','!series_matrix_table_begin')):print(line[:15000],flush=True)
    if line.startswith('!series_matrix_table_begin'): break
u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{base}/{series}/suppl/'
r=requests.get(u,timeout=90);open('/app/data/'+series+'/supp_index.html','w').write(r.text)
print(r.text,flush=True)
