import json, pathlib, urllib.request, concurrent.futures, hashlib, time
root=pathlib.Path('/app/data/raw/depmap24q4'); root.mkdir(parents=True,exist_ok=True)
meta=json.load(open('/app/data/raw/figshare_depmap24q4.json'))
wanted={
 'Model.csv','AvanaGuideMap.csv','AvanaLogfoldChange.csv','AvanaRawReadcounts.csv',
 'CRISPRGeneEffect.csv','OmicsSomaticMutations.csv',
 'OmicsExpressionProteinCodingGenesTPMLogp1.csv','OmicsCNGene.csv','README.txt',
 'CRISPRScreenMap.csv','CRISPRInferredModelEfficacy.csv','CRISPRInferredGuideEfficacy.csv',
 'AchillesCommonEssentialControls.csv','AchillesNonessentialControls.csv'
}
files=[f for f in meta['files'] if f['name'] in wanted]
def get(f):
    p=root/f['name']
    if p.exists() and p.stat().st_size==f['size']:
        print('exists',f['name'],f['size'],flush=True); return
    tmp=p.with_suffix(p.suffix+'.part')
    for attempt in range(3):
        try:
            req=urllib.request.Request(f['download_url'],headers={'User-Agent':'evidence-analysis/1.0'})
            with urllib.request.urlopen(req,timeout=180) as r, open(tmp,'wb') as w:
                while chunk:=r.read(1024*1024): w.write(chunk)
            if tmp.stat().st_size!=f['size']: raise ValueError((tmp.stat().st_size,f['size']))
            tmp.rename(p)
            h=hashlib.md5(p.open('rb').read()).hexdigest() if p.stat().st_size<40_000_000 else None
            print('downloaded',f['name'],f['size'],'md5',h,'computed_md5',f.get('computed_md5'),flush=True)
            return
        except Exception as e:
            print('retry',f['name'],attempt,str(e),flush=True); time.sleep(3)
    raise RuntimeError(f['name'])
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
    list(ex.map(get,files))
