import sys,requests,json,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
ids=['200175917','200153541','200067784','200294021','200149665','200154683']
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60)
print(r.status_code); d=r.json()['result'];
for i in ids:
 x=d[i]; print('\n',i); print(json.dumps(x,indent=1)[:10000])
