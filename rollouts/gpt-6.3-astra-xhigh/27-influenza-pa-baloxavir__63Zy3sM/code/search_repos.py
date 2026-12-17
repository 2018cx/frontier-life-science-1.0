import requests
for q in ['influenza PA endonuclease resistance mutation','influenza PA DMS polymerase mutant','influenza PA baloxavir data','influenza virus PA fitness scan']:
 r=requests.get('https://api.github.com/search/repositories',params={'q':q,'per_page':10},timeout=30);print('\n',q,r.status_code)
 for x in r.json().get('items',[]): print(x['full_name'],x.get('description'))
