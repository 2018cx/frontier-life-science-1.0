import concurrent.futures,json,requests,pathlib
p=pathlib.Path('/app/data/raw')
ls=[]
for a in ('PXD071928','PXD058715','PXD082501'):
 for d in json.loads((p/(a+'.json')).read_text()):
  n=d['fileName'];
  if n=='Raw_Data.zip' or not n.endswith(('.zip','.xlsx','.tsv','.fasta')):continue
  u=next(x['value'] for x in d['publicFileLocations'] if x['value'].startswith('ftp:')).replace('ftp:','https:',1);ls.append((n,u))
ls+= [('human_refseq','https://rest.uniprot.org/uniprotkb/P02766.json'),('pan_e85_head','https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/icd10-E85-both_sexes.tsv.bgz'),('af_gnomad','https://gnomad.broadinstitute.org/api')]
def f(item):
 n,u=item
 try:
  r=requests.get(u,timeout=45,headers={'Range':'bytes=0-30000'} if n=='pan_e85_head' else {});print(n,r.status_code,len(r.content));
  if r.ok:(p/n).write_bytes(r.content)
 except Exception as e:print(n,e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,ls))
