import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
for sid in ['GCST90018961','GCST90132315','GCST005195','GCST006307']:
 out=[]; page=0
 while True:
  r=requests.get('https://www.ebi.ac.uk/gwas/rest/api/v2/associations',params={'accession_id':sid,'size':100,'page':page},timeout=60)
  if r.status_code!=200: print(sid,'status',r.status_code);break
  aa=r.json().get('_embedded',{}).get('associations',[]); out+=aa; print(sid,page,len(aa))
  if len(aa)<100:break
  page+=1
 open(f'/app/data/raw/gwas_assoc_{sid}.json','w').write(json.dumps(out,indent=2))
 print('total',len(out),'loci17',len([a for a in out if any(str(x).startswith('17:') for x in a.get('locations',[]))]))
 for a in out:
  if any(str(x).startswith('17:') for x in a.get('locations',[])):
   print(a.get('locations'),a.get('strongest_allele'),a.get('p_value'),a.get('beta'),a.get('odds_ratio'))
