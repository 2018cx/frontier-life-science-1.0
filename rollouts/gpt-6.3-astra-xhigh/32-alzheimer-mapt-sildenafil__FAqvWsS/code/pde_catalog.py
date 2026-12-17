from pathlib import Path
import requests, json,gemmi as g,os,concurrent.futures as cf
os.chdir(Path(__file__).resolve().parent)
def get(x):
 f=Path('cifs/'+x+'.cif.gz');
 if not f.exists():
  r=requests.get('https://files.rcsb.org/download/'+x.upper()+'.cif.gz',timeout=35);r.raise_for_status();f.write_bytes(r.content)
 b=g.cif.read(str(f)).sole_block();return x+' '+str([g.cif.as_string(n) for n in b.find_values('_pdbx_entity_nonpoly.name') if any(i in n.lower() for i in ['guan','gmp','guo','purin','guani'])])
with cf.ThreadPoolExecutor(5) as p:
 for s in p.map(get,sorted({i['pdb_id'] for i in json.load(open('pde_structures.json'))['O76074']})):print(s,flush=True)
