import requests
# Common open-access GCS mirror for GEO supplementary files: gs://gcp-public-data--ncbi-geo
for gse,fn in [
 ('GSE94335','GSE94335_PostQC_all_sample_TPM.txt.gz'),
 ('GSE146374','GSE146374_RawExpData_67Indivs.csv.gz'),
 ('GSE58434','GSE58434_All_Sample_FPKM_Matrix.txt.gz'),
]:
 for u in [
  f'https://storage.googleapis.com/gcp-public-data--ncbi-geo/series/{gse}/suppl/{fn}',
  f'https://storage.googleapis.com/gcp-public-data--ncbi-geo/{gse}/suppl/{fn}',
  f'https://storage.googleapis.com/gcp-public-data--ncbi-geo/geo/series/{gse[:-3]}nnn/{gse}/suppl/{fn}',
 ]:
  try:
   r=requests.head(u,timeout=20)
   print(gse,u.split('/')[4:],r.status_code,r.headers.get('content-length'))
  except Exception as e: print('ERR',e)
