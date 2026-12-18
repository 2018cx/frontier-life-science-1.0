import requests,concurrent.futures,re
urls=[
'https://sourceforge.net/projects/charming-magic/files/latest/download',
'https://raw.githubusercontent.com/charming-magic/data/master/davis.txt',
'https://raw.githubusercontent.com/haiping-zhang/deep-dta-agent/master/data/davis/affinity_table.txt',
'https://raw.githubusercontent.com/thinng/GraphDTA/master/data/davis/Y',
'https://raw.githubusercontent.com/yunshengb/drug-repurposing-hub/master/data/davis.txt',
'https://raw.githubusercontent.com/leelabcnbc/leelabcnbc-datasets/main/davis/Y',
'https://raw.githubusercontent.com/LinHongju/DeepDTA-YF/master/data/davis/affinity',
'https://raw.githubusercontent.com/francescopatane/thesis/master/data/davis/Y',
'https://ndownloader.figshare.com/files/11907899',
'https://ndownloader.figshare.com/files/11907902',
]
def get(u):
 try:
  r=requests.get(u,timeout=15)
  return u,r.status_code,r.headers.get('content-type'),len(r.content),r.text[:160] if 'text' in r.headers.get('content-type','') else repr(r.content[:50])
 except Exception as e:return u,type(e).__name__,'',0,''
with concurrent.futures.ThreadPoolExecutor(max_workers=9) as ex:
 for x in ex.map(get,urls):print(x)
# Keep analysis separate: kinome bioassay matrix fields document shape and measurement units inferred Kd already from method paper.
