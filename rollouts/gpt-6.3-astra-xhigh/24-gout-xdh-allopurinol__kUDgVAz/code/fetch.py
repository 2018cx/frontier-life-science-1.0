from pathlib import Path
import requests,concurrent.futures,sys,time
base=Path(__file__).resolve().parent
raw=base/'raw'
def get(pair):
 name,url=pair
 p=raw/name
 if p.exists():return (name,p.stat().st_size)
 try:
  for i in range(2):
   r=requests.get(url,timeout=45)
   if r.ok:break
  if not r.ok:return (name,r.status_code,r.text[:100])
  p.write_bytes(r.content)
  return (name,len(r.content),r.content[:35])
 except Exception as e:return name,str(e)
def fetch(d):
 with (base/'logs/sources.tsv').open('a') as f:
  for name,url in d.items():f.write(name+'\t'+url+'\n')
 with concurrent.futures.ThreadPoolExecutor(8) as ex:
  for v in ex.map(get,d.items()):print(v,flush=True)
if __name__=='__main__':
 d={n+'.json':'https://clinicaltrials.gov/api/v2/studies/'+n for n in 'NCT00174915 NCT01988402 NCT00102440 NCT00829829 NCT02579096 NCT02279641 NCT02498652 NCT06056570 NCT01451645 NCT00430248 NCT02038179 NCT01391325'.split()}
 d.update({n+'.cif':'https://files.rcsb.org/download/'+n+'.cif' for n in '3BDJ 8J79 1FIQ 3EUB 3NRZ 3NVY 3ETR 3B9J 3NS1 3NVV 3NVZ'.split()})
 d.update({n+'.fasta':'https://rest.uniprot.org/uniprotkb/'+n+'.fasta' for n in ['P47989','P80457']})
 d.update({n+'.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+n+'/SDF' for n in ['allopurinol','oxypurinol','xanthine','hypoxanthine','uric%20acid']})
 fetch(d)
