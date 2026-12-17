from common import *
# Search index returns only numeric ids and matching experimental keywords for selection. No conclusions.
def run(q):
 p={'query.title':q,'select':'DOI,volume,issue,page,title','filter':'prefix:10.1254,type:journal-article','rows':100}
 r=requests.get('https://api.crossref.org/works',params=p,timeout=20);
 if r.status_code!=200:print(q,r.status_code);return {}
 ids={}
 for a in r.json()['message']['items']:
  text=' '.join(a.get('title',[])).lower();keys=sorted(set(re.findall(r'omeprazole|lansoprazole|nc-1300|gastric|histamine|carbachol|gastrin|acid secretion|dogs|atpase|vesicle|parietal|proton pump|hog|rabbit|rat\b',text)))
  if not re.search('10.1254/(jjp|fpj|jphs)\\.',a['DOI']) or len(keys)<2:continue
  if 'gastric' in keys or 'atpase' in keys or 'omeprazole' in keys:ids[a['DOI']]=(a.get('volume'),a.get('issue'),a.get('page'),keys)
 return ids
if __name__=='__main__':
 with futures.ThreadPoolExecutor(1) as t:
  results={}
  for r in t.map(run,['omeprazole','gastric H K ATPase','omeprazole acid secretion omeprazole','gastric proton pump','gastric acid secretion dogs','lansoprazole']):results.update(r)
 for k,(v,i,p,keys) in sorted(results.items()):
  if 'omeprazole' in keys or 'lansoprazole' in keys or 'atpase' in keys or 'proton pump' in keys or ('dogs' in keys and 'acid secretion' in keys):print(k,v,i,p,','.join(keys))
