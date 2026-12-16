import sys
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
for q in ['DepMap PRISM 24Q4','PRISM Repurposing 24Q4','DepMap drug response 24Q4','PRISM primary screen']:
 r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':q,'page_size':100},timeout=120)
 print('\n',q,r.status_code)
 if r.status_code==200:
  for x in r.json()[:30]: print(x['id'],x['title'],x.get('published_date'),x.get('url_public_html'))
