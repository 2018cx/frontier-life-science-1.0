from concurrent.futures import ThreadPoolExecutor
import requests
urls={
'ema.pdf':'https://www.ema.europa.eu/en/documents/assessment-report/sotyktu-epar-public-assessment-report_en.pdf',
'aus.pdf':'https://www.tga.gov.au/sites/default/files/2024-01/auspar-sotyktu-240105.pdf',
'healthcanada.html':'https://dhpp.hpfb-dgpsa.ca/review-documents/resource/SBD1691177910103',
}
def f(item):
 k,u=item
 try:
  r=requests.get(u,timeout=30); print(k,r.status_code,len(r.content),flush=True)
  if r.ok: open('data/'+k,'wb').write(r.content)
 except Exception as e: print(e)
with ThreadPoolExecutor() as p: list(p.map(f,urls.items()))
