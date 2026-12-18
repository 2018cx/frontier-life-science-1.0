import requests,pathlib,hashlib,json
files=json.load(open('/app/analysis/depmap_article.json'))['files']
names=['README.txt','AchillesScreenQCReport.csv','AvanaGuideMap.csv','AvanaRawReadcounts.csv','OmicsAbsoluteCNGene.csv']
out=pathlib.Path('/app/analysis/depmap24q2')
for f in files:
 if f['name'] not in names:continue
 r=requests.get(f['download_url'],stream=True,timeout=60);r.raise_for_status()
 h=hashlib.md5();n=0
 with (out/f['name']).open('wb') as o:
  for c in r.iter_content(4*1024*1024):o.write(c);h.update(c);n+=len(c)
 print(f['name'],n,h.hexdigest(),'expected',f['supplied_md5'],flush=True)
