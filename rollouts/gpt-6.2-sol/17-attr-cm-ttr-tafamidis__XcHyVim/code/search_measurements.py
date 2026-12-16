import requests,concurrent.futures
qt=['transthyretin subunit exchange','transthyretin tetramer dissociation','transthyretin kinetic stability','transthyretin dissociation rates','transthyretin V122I','transthyretin source data','ATTR cardiomyopathy GWAS','wild type transthyretin autopsy','transthyretin aging']
def run(t):
 try:
  a=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':t,'limit':55},timeout=20); m=a.json(); print(t,a.status_code,[(d['id'],d['title']) for d in m if isinstance(d,dict) and any(x in d['title'].lower() for x in ['transthyretin','amyloid','tafamidis','ttr ','denatur','exchange'])][:30]);
 except Exception as e:print(e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(run,qt))
