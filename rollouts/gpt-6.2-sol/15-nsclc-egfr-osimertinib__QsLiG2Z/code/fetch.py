import requests as r, concurrent.futures as c, pathlib as p, hashlib, json
root=p.Path('data/raw')
urls={}
select={'AchillesCommonEssentialControls.csv','AchillesNonessentialControls.csv','AchillesScreenQCReport.csv','AvanaGuideMap.csv','CRISPRGeneEffect.csv','CRISPRGeneEffectUncorrected.csv','Model.csv','README.txt','OmicsSomaticMutationsMAFProfile.maf','OmicsProfiles.csv','OmicsDefaultModelProfiles.csv','ScreenSequenceMap.csv','CRISPRScreenMap.csv','secondary-screen-replicate-collapsed-logfold-change.csv','secondary-screen-replicate-collapsed-treatment-info.csv','secondary-screen-readme.txt','primary-screen-replicate-collapsed-logfold-change.csv','primary-screen-replicate-collapsed-treatment-info.csv','primary-screen-readme.txt','primary-screen-cell-line-info.csv','secondary-screen-cell-line-info.csv'}
for a in ['depget','azdrugs']:
 for f in json.loads((root/('discover_'+a)).read_text())['files']:
  if f['name'] in select:urls[f['name']]=(f['download_url'],f['computed_md5'])
for pdb in ['4ZAU','4ZJV','5EDP','6JX0','6JX4','6JX3','6LUD','6LUE','6LUB','6LUC']:
 urls[pdb+'.cif']=(f'https://files.rcsb.org/download/{pdb}.cif',None)
urls['osimertinib.sdf']=('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71496458/SDF',None)
urls['EGFR.fasta']=('https://rest.uniprot.org/uniprotkb/P00533.fasta',None)
def f(q):
 n,(u,h)=q;t=root/n
 try:
  if t.exists():return
  with r.get(u,timeout=(15,90),stream=True) as a:
   a.raise_for_status();m=hashlib.md5()
   with t.with_suffix(t.suffix+'.tmp').open('wb') as o:
    for b in a.iter_content(1024*1024):m.update(b);o.write(b)
   assert h is None or h==m.hexdigest(),(h,m.hexdigest());t.with_suffix(t.suffix+'.tmp').replace(t)
  print(n,t.stat().st_size,m.hexdigest(),flush=True)
 except Exception as e:print(n,repr(e),flush=True)
with c.ThreadPoolExecutor(max_workers=12) as e:list(e.map(f,urls.items()))
