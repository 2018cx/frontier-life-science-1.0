import sys,requests,json,time,re
sys.path.insert(0,'/app/analysis/scripts');from netutil import install_dns_map;install_dns_map()
base='https://www.ebi.ac.uk/gwas/rest/api/v2/associations'
rows=[];page=0
while True:
 
 for attempt in range(8):
  try:
   r=requests.get(base,params={'efo_trait':'asthma','page':page,'size':200},timeout=300);r.raise_for_status();d=r.json();break
  except Exception as e:
   print('retry',page,attempt,type(e).__name__);time.sleep(3+attempt*2)
 else: raise SystemExit('page failed')
 x=d.get('_embedded',{}).get('associations',[]);rows+=x
 print('page',page,'rows',len(x),'total',d['page']['totalElements'])
 if page+1>=d['page']['totalPages']:break
 page+=1;time.sleep(.2)
json.dump(rows,open('/app/analysis/metadata/gwas_asthma_associations.json','w'))
start,end=27755283,27800758
hits=[]
for x in rows:
 for loc in x.get('locations',[]):
  m=re.match(r'(?:chr)?(\d+):(\d+)',loc)
  if m and m.group(1)=='17' and start-100000<=int(m.group(2))<=end+100000:
   hits.append(x);break
print('asthma associations',len(rows),'within NOS2 +/-100kb',len(hits))
for x in hits:
 print(x['association_id'],x['p_value'],x['locations'],x.get('mapped_genes'),x.get('efo_traits'),x.get('snp_effect_allele'),x.get('beta'),x.get('pubmed_id'))
json.dump(hits,open('/app/analysis/results/gwas_asthma_NOS2_region_hits.json','w'),indent=2)
