from pathlib import Path
import concurrent.futures as cf, json, requests, gzip, os
os.chdir(Path(__file__).resolve().parent)
ids=sorted({i['pdb_id'] for i in json.load(open('tau_structures.json'))['P10636']}|{i['pdb_id'] for i in json.load(open('via_list.json'))['VIA']})
def dl(x):
 f=Path('cifs',x+'.cif.gz');url='https://files.rcsb.org/download/'+x.upper()+'.cif.gz'
 if f.exists():return True
 try:
  r=requests.get(url,timeout=45);r.raise_for_status();assert gzip.decompress(r.content)[:5]==b'data_';f.write_bytes(r.content);return True
 except Exception as e:print(x,str(e),flush=True);return False
with cf.ThreadPoolExecutor(5) as p: print('CIFs',sum(p.map(dl,ids)),'of',len(ids))
