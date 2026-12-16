import sys,json,urllib.parse
sys.path.insert(0,'/app/analysis/scripts')
import netfetch,requests
q=sys.argv[1]
url='https://patents.google.com/xhr/query?url='+urllib.parse.quote('q='+q,safe='')+'&exp='
r=requests.get(url,timeout=120); print('status',r.status_code,'url',url,file=sys.stderr)
d=r.json(); out=[]
for c in d.get('results',{}).get('cluster',[]):
 for x in c.get('result',[]):
  p=x.get('patent',{})
  out.append({k:p.get(k) for k in ['publication_number','title','priority_date','filing_date','publication_date','assignee','inventor','snippet']})
print(json.dumps({'query':q,'total':d.get('results',{}).get('total_num_results'),'results':out},indent=1))
