exec(open('start.py').read().split('urls=')[0]);import json
pdbs={x['pdb_id'] for x in json.load(open('map'))['O14744'] if x['pdb_id'][0] in '89'};print(pdbs)
def scan(p):
 try:
  r=requests.get('https://files.rcsb.org/download/'+p.upper()+'.cif',timeout=25);print(p,r.status_code,'A1BLM' in r.text,flush=True)
  if 'A1BLM' in r.text:open(p+'.cif','wb').write(r.content)
 except:pass
with cf.ThreadPoolExecutor(9) as ex:list(ex.map(scan,pdbs))
