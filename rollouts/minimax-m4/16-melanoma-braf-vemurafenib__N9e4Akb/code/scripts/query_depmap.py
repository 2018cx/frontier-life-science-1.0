import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
urls=['https://depmap.org/portal/download/api/downloads','https://depmap.org/portal/api/downloads','https://depmap.org/portal/download/']
for u in urls:
 try:
  r=requests.get(u,timeout=120); print(u,r.status_code,len(r.content),r.headers.get('content-type'),r.text[:500])
  open('/app/analysis/outputs/depmap_downloads_'+str(urls.index(u))+'.txt','wb').write(r.content)
 except Exception as e: print(u,e)
