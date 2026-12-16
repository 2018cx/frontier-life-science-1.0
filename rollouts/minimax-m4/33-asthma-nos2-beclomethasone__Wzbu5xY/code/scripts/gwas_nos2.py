import sys,requests,json,re,time
sys.path.insert(0,'/app/analysis/scripts');from netutil import install_dns_map;install_dns_map()
base='https://www.ebi.ac.uk/gwas/rest/api/v2/associations'
allrows=[]
for extended in [False,True]:
    page=0
    while True:
        params={'mapped_gene':'NOS2','page':page,'size':100}
        if extended:params['extended_geneset']='true'
        r=requests.get(base,params=params,timeout=180);r.raise_for_status();d=r.json()
        rows=d.get('_embedded',{}).get('associations',[])
        for x in rows:
            x['_query_extended']=extended
        allrows+=rows
        print('extended',extended,'page',page,'rows',len(rows),'total',d.get('page',{}).get('totalElements'))
        if page+1>=d.get('page',{}).get('totalPages',0):break
        page+=1;time.sleep(.2)
json.dump(allrows,open('/app/analysis/metadata/gwas_nos2_associations.json','w'),indent=2)
# de-duplicate association IDs, retaining direct/extended flags
by={}
for x in allrows:
    y=by.setdefault(x['association_id'],dict(x));y['_query_extended']=y.get('_query_extended',False) or x['_query_extended']
rows=list(by.values())
print('unique',len(rows))
terms=[]
for x in rows:
    traits=[t.get('efo_trait','') for t in x.get('efo_traits',[])]+x.get('reported_trait',[])+[t.get('efo_trait','') for t in x.get('bg_efo_traits',[])]
    text=' | '.join(traits)
    if re.search(r'asthma|bronch|airway|exhaled nitric|FeNO|pulmonary|lung',text,re.I):
        terms.append((x['association_id'],x.get('p_value'),x.get('locations'),x.get('mapped_genes'),traits,x.get('snp_effect_allele'),x.get('beta'),x.get('pubmed_id')))
print('respiratory/asthma-like',len(terms))
for t in terms:print(t)
json.dump(terms,open('/app/analysis/results/gwas_nos2_respiratory_hits.json','w'),indent=2)
# trait counts
from collections import Counter
c=Counter()
for x in rows:
    for t in x.get('efo_traits',[]):c[t.get('efo_trait')]+=1
print('top traits',c.most_common(30))
