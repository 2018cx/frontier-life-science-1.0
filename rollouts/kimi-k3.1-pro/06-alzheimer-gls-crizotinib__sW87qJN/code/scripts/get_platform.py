import requests,sys
p=sys.argv[1]
r=requests.get(f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/{p[:-3]}nnn/{p}/annot/{p}.annot.gz',timeout=120);print(p,r.status_code,len(r.content))
if r.status_code==200:open('/app/data/'+p+'.annot.gz','wb').write(r.content)
if r.status_code!=200:
 u='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi';r=requests.get(u,params={'acc':p,'targ':'self','form':'text','view':'full'},timeout=120);print('soft',r.status_code,len(r.content));open('/app/data/'+p+'.soft','w').write(r.text)
