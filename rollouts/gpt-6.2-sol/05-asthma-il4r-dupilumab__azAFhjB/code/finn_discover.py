import requests
for tag in ('J10_ASTHMA','ASTHMA','CHILDHOOD_ASTHMA','J10_ASTHMA_STRICT'):
 pre=f'summary_stats/release/finngen_R12_{tag}'; r=requests.get('https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o',params={'prefix':pre,'maxResults':35},timeout=12); print(tag,[(x['name'],x['size']) for x in r.json().get('items',[])],flush=True)
