import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
for q in ['DepMap Public 25Q2','DepMap Public 24Q4','DepMap Public 24Q2','DepMap CRISPR raw counts']:
 r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':q,'page_size':100},timeout=120)
 print('\n',q,r.status_code,len(r.content),r.text[:100] if r.status_code!=200 else '')
 if r.status_code==200:
  for x in r.json()[:50]: print(x['id'],x['title'],x.get('published_date'),x.get('url_public_html'))
