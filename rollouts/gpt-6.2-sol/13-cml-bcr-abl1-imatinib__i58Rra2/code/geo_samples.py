import requests,concurrent.futures,pathlib
ids=[242036,321679,296507,244990,62121,303378]
fields=('^SAMPLE','!Sample_title','!Sample_geo_accession','!Sample_characteristics_ch1','!Sample_treatment_protocol_ch1','!Sample_data_processing','!Sample_supplementary_file','!Sample_relation','!Sample_source_name_ch1')
def f(i):
 u='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
 for j in range(3):
  try:
   r=requests.get(u,params={'acc':f'GSE{i}','targ':'all','view':'brief','form':'text'},timeout=25);r.raise_for_status();break
  except Exception as e: print(i,e,flush=True)
 else:return
 t='\n'.join(l for l in r.text.splitlines() if l.startswith(fields)); pathlib.Path(f'analysis/raw/GSE{i}.samples').write_text(t); print(i,len(t),flush=True)
with concurrent.futures.ThreadPoolExecutor(10) as e: list(e.map(f,ids))
