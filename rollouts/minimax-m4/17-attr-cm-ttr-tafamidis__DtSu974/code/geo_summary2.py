import sys,requests,json,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
ids=['200317994','200234820','200291559','200286368','200260461','200243750','200176119','200092926','200262750','200157386','200080242','200272144','200272063','200165155','200069952','200051334','100000339']
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=120)
d=r.json()['result']
for i in ids:
 x=d.get(i,{}); print('\n',i,x.get('accession'),x.get('title'),'|',x.get('taxon'),'|',x.get('gdstype'),'| n',x.get('n_samples')); print(x.get('summary','')[:1200]); print('supp',x.get('suppfile'),x.get('ftplink'))
