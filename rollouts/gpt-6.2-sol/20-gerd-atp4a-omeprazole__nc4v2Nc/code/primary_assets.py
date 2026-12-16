import requests,concurrent.futures,pathlib
U={
 'blood.pdf':'https://ashpublications.org/blood/article-pdf/118/24/6418/1343163/zh805011006418.pdf',
 'blood.fig':'https://ashpublications.org/view-large/figure/7208609/zh89991156060001.jpeg',
 'plos.xml':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0166204&type=manuscript',
 'trial.xml':'https://api.rsswiley.com/',
 'cats.html':'https://academic.oup.com/jvim/article/31/3/734/8449196',
 'calvete.pdf':'https://academic.oup.com/hmg/article-pdf/24/10/2914/17260986/ddv054.pdf',
 'air.json':'https://api.figshare.com/v2/articles/34369113',
 'trial-s.json':'https://api.crossref.org/works?query.bibliographic=Boyce%20Warrington%20netazepide%20omeprazole%20placebo%20acidity&rows=1&select=title,DOI,link',
 'plos-s.json':'https://api.crossref.org/works?query.bibliographic=Kaguelidou%20Dose-Finding%20Study%20of%20Omeprazole%20Gastric%20pH%20Neonates&rows=1&select=title,DOI,link',
 'parietal.json':'https://api.crossref.org/works?query.bibliographic=acid%20secretion%20parietal%20cell%20omeprazole%20histamine%20carbachol%20pentagastrin&rows=10&select=title,DOI,link,alternative-id',
 'old.json':'https://api.crossref.org/works?query.bibliographic=Wallmark%20Brandstrom%20Larsson%20omeprazole%20active%20inhibitor%20acid%20induced&rows=3&select=title,DOI,link,alternative-id',
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('Content-Type'),flush=True)
  if r.ok:
   pathlib.Path('analysis/raw',k).write_bytes(r.content)
   if k.endswith('.json'):
    j=r.json();print(k,j.get('message',{}).get('items',j.get('files',[])),flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
