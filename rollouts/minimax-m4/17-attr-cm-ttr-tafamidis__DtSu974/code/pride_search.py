import sys,requests,json,urllib.parse
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
urls=[
'https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=transthyretin',
'https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=amyloidosis',
'https://www.ebi.ac.uk/pride/ws/archive/v2/projects?keyword=transthyretin',
'https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets?keyword=transthyretin'
]
for u in urls:
 try:
  r=requests.get(u,timeout=60); print('\n',u,r.status_code,len(r.content),r.text[:3000])
 except Exception as e: print(e)
