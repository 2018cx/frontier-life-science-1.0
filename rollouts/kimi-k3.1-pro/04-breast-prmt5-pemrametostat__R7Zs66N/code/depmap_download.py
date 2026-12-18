import requests,pathlib,json,hashlib,concurrent.futures
article=requests.get('https://api.figshare.com/v2/articles/25880521',timeout=60).json()
pathlib.Path('/app/analysis/depmap_article.json').write_text(json.dumps(article,indent=2))
files=article['files']
print('RELEASE',article['title'],article['doi'],article['version']);print('FILES')
for f in files: print(f['name'],f['size'],f['download_url'],f['supplied_md5'])
selected=[f for f in files if f['name'] in ['CRISPRGeneEffect.csv','Model.csv','OmicsExpressionProteinCodingGenesTPMLogp1.csv','OmicsCNGene.csv','OmicsSomaticMutations.csv','OmicsExpressionGeneFullLengthEff.csv']]
datadir=pathlib.Path('/app/analysis/depmap24q2');datadir.mkdir(exist_ok=True)
def dl(f):
 path=datadir/f['name']
 if path.exists() and path.stat().st_size==f['size'] and f['supplied_md5']==hashlib.md5(path.read_bytes()).hexdigest(): return 'EXISTING '+str(f)
 r=requests.get(f['download_url'],timeout=60,stream=True);r.raise_for_status()
 h=hashlib.md5(); n=0
 with path.open('wb') as out:
  for chunk in r.iter_content(1024*1024):out.write(chunk);h.update(chunk);n+=len(chunk)
 assert n==f['size'],(n,f['size']);assert h.hexdigest()==f['supplied_md5'],(h.hexdigest(),f['supplied_md5'])
 return 'DOWNLOADED '+f['name']+' '+str(n)+' bytes MD5 '+h.hexdigest()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for result in ex.map(dl,selected):print(result,flush=True)
