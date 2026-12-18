import requests,json,re
base='https://comptox.epa.gov/dashboard-api/ccdapp1'
for name,dtx in [('beclomethasone','DTXSID5040750'),('bdp','DTXSID3048730'),('b17mp','DTXSID20203899')]:
 out={}
 for label,ep in [('summary','/bioactivity-summary/search/by-dtxsid'),('assays','/bioactivity-assay/search/by-dtxsid')]:
  r=requests.get(base+ep,params={'id':dtx,'page':0,'size':10000},timeout=60);r.raise_for_status();out[label]=r.json();print(name,label,len(r.content),out[label].get('page'))
 json.dump(out,open(f'/app/analysis/comptox_{name}.json','w'))
