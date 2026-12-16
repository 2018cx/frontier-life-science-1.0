import requests,concurrent.futures
qs={'sp':'Stomachs of mice lacking the gastric H,K-ATPase alpha-subunit have achlorhydria','scar':'Gastric H+,K+-adenosine triphosphatase beta subunit is required for normal function','wall':'Evidence for acid-induced transformation of omeprazole into an active inhibitor','fel':'Substituted benzimidazoles inhibit gastric acid secretion by blocking H+ K+ ATPase','rode':'omeprazole inhibition acid secretion mouse histamine carbachol fundic gland','ap':'ATP4A R703C achlorhydria mutation gastric neuroendocrine tumors mouse','block':'effects omeprazole histamine carbachol pentagastrin acid secretion omeprazole'}
def f(x):
 k,q=x
 for base,params in [('https://api.crossref.org/works',{'query.title':q,'rows':3,'select':'title,DOI,link,alternative-id','mailto':'research@example.org'}),('https://api.semanticscholar.org/graph/v1/paper/search',{'query':q,'limit':3,'fields':'title,openAccessPdf,externalIds'})]:
  try:
   r=requests.get(base,params=params,timeout=12); j=r.json(); print(k,base, j.get('data',j.get('message')),flush=True)
  except Exception as e:print(k,base,e,r.status_code if 'r'in locals() else '',flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,qs.items()))
