import requests,concurrent.futures
Q=['cardiomyopathy variants SHaRe','cardiomyopathy MYH7 cohort','cardiac genetic variation','hypertrophic cardiomyopathy case variants','SarcAsM','mavacamten myosin ATPase','mavacamten force contractility']
def query(q):
 z=requests.get('https://zenodo.org/api/records',params={'q':q,'size':10},timeout=20);print(z.status_code,q,[(r['id'],r['metadata']['title'],[(f['key'],f['size']) for f in r.get('files',[])][:8]) for r in z.json().get('hits',{}).get('hits',[]) if r.get('files')])
with concurrent.futures.ThreadPoolExecutor() as e: list(e.map(query,Q))
