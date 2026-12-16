import sys,requests,json,re,time;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
base='https://www.ebi.ac.uk/gwas/rest/api/v2/studies'
for p in range(0,30):
 r=requests.get(base,params={'full_pvalue_set':'true','size':1000,'page':p},timeout=60);r.raise_for_status();j=r.json();arr=j.get('_embedded',{}).get('studies',[])
 hits=[s for s in arr if re.search(r'urate|uric acid',s.get('disease_trait') or '',re.I)]
 if hits:
  for s in hits: print(s['accession_id'],repr(s['disease_trait']),s.get('initial_sample_size'),s.get('pubmed_id'))
 print('page',p,'of',j.get('page',{}).get('totalPages'),file=sys.stderr)
 if p+1>=j.get('page',{}).get('totalPages',1):break
