import requests,concurrent.futures,re,json
from pathlib import Path
root=Path('/app/data/raw')
def get(u,**kw): return requests.get(u,timeout=20,**kw)
def rcsb(phrase):
 q={'query':{'type':'terminal','service':'full_text','parameters':{'value':phrase}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':200}}}
 r=get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)}); print(phrase,r.status_code,r.text[:210]);
 if r.ok and r.text: (root/('search_'+phrase.replace(' ','_')+'.json')).write_text(r.text); print(phrase,[v['identifier'] for v in r.json()['result_set']])
def manifests():
 for release in ['12','13','14']:
  r=get(f'https://storage.googleapis.com/finngen-public-data-r{release}/summary_stats/finngen_R{release}_manifest.tsv'); print('finngen',release,r.status_code,[s for s in r.text.splitlines() if 'amyloido' in s.lower()][:25]);
  if r.ok:(root/f'fg_r{release}_manifest.tsv').write_text(r.text)
def pan():
 for u in ['https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phenotype_manifest.tsv.bgz','https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phenotype_manifest.tsv','https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=41270']:
  r=get(u); print(u,r.status_code,len(r.content));
  if r.ok and 'amazonaws' in u:(root/u.split('/')[-1]).write_bytes(r.content)
def pdbe():
 u='https://www.ebi.ac.uk/pdbe/search/pdb/select';
 for q in ['transthyretin','text:transthyretin','pdb_id:3tct','title:*transthyretin*']:
  r=get(u,params={'q':q,'fl':'pdb_id,title,resolution','rows':200,'wt':'json'}); print('pdbe',q,r.status_code,r.text[:350]);
  if r.ok: (root/('pdbe_'+re.sub(r'\W','_',q)+'.json')).write_text(r.text)
with concurrent.futures.ThreadPoolExecutor() as ex:
 for f in [ex.submit(rcsb,p) for p in ('transthyretin','transthyretin amyloid fibril','tafamidis')]+[ex.submit(f) for f in (manifests,pan,pdbe)]:
  try:f.result()
  except Exception as e:print(e)
