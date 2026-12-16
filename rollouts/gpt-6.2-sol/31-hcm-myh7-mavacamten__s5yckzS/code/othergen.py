import requests,concurrent.futures,zipfile,io
u=['https://www.cardiodb.org/ACGV/','https://gnomad.broadinstitute.org/help/cardiomyopathy','https://zenodo.org/records/24798142/files/Inherited-cardiomyopathies-v1.0.0.zip?download=1','https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_HYPTROCARD.gz.tbi','https://r12.finngen.fi/api/phenos']
def go(v):
 try:
  z=requests.get(v,timeout=15,stream=True);print(z.status_code,z.headers.get('Content-Length'),z.url)
  if 'zip?' in v and z.ok: print(zipfile.ZipFile(io.BytesIO(z.content)).namelist()[:40]);
 except Exception as e:print(str(e))
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(go,u))
