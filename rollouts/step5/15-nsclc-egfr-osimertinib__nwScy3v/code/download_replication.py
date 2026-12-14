import json,pathlib,urllib.request,concurrent.futures
jobs=[]
# 24Q4 uncorrected dependency, to separate copy-number correction effects.
j=json.load(open('/app/data/raw/figshare_depmap24q4.json'))
for f in j['files']:
 if f['name'] in ['CRISPRGeneEffectUncorrected.csv','ScreenGeneEffect.csv','ScreenSequenceMap.csv']:
  jobs.append((pathlib.Path('/app/data/raw/depmap24q4'),f))
# 23Q4 model/effect/mutation/CN/expression for temporal replication.
j=json.load(open('/app/data/raw/figshare_depmap23q4.json'))
for f in j['files']:
 if f['name'] in ['Model.csv','CRISPRGeneEffect.csv','OmicsSomaticMutations.csv','OmicsExpressionProteinCodingGenesTPMLogp1.csv','OmicsCNGene.csv']:
  jobs.append((pathlib.Path('/app/data/raw/depmap23q4'),f))
def get(job):
 root,f=job;root.mkdir(parents=True,exist_ok=True);p=root/f['name']
 if p.exists() and p.stat().st_size==f['size']:print('exists',p,flush=True);return
 tmp=p.with_suffix(p.suffix+'.part')
 with urllib.request.urlopen(f['download_url'],timeout=180) as r,open(tmp,'wb') as w:
  while c:=r.read(1024*1024):w.write(c)
 if tmp.stat().st_size!=f['size']:raise ValueError((p,tmp.stat().st_size,f['size']))
 tmp.rename(p);print('downloaded',p,p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(get,jobs))
