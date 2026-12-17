"""Retrieve the observation workbook, reference sequence, and PDB coordinate files."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json, requests, hashlib, time
root=Path(__file__).resolve().parent
cache=root/'source'
cache.mkdir(exist_ok=True)
urls={'jci.insight.148841.sdd1.xlsx': 'https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx',
      'P13569.fasta':'https://rest.uniprot.org/uniprotkb/P13569.fasta',
      'P13569_all.json':'https://www.ebi.ac.uk/pdbe/api/mappings/all_isoforms/P13569',
      'P13569_pdb.json':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P13569',
      'VX7_pdb.json':'https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/VX7',
      'VX7.cif':'https://files.rcsb.org/ligands/download/VX7.cif'}
def retrieve(name):
    dest=cache/name
    for attempt in range(3):
        if dest.exists():return name
        try:
            resp=requests.get(urls[name],timeout=45)
            resp.raise_for_status()
            if name.endswith('.cif'):assert resp.content[:5]==b'data_'
            dest.write_bytes(resp.content)
            return name
        except Exception as err:
            if attempt==2:return (name,repr(err))
            time.sleep(1)

def get_all(names):
    with ThreadPoolExecutor(max_workers=4) as pool:
        for done in pool.map(retrieve,names):print(done,flush=True)
get_all(list(urls))
chains=json.loads((cache/'P13569_all.json').read_text())['P13569']['PDB']
cftr={p.upper() for p,maps in chains.items() if min(t['unp_start'] for t in maps)<=312<=max(t['unp_end'] for t in maps)}
best=json.loads((cache/'P13569_pdb.json').read_text())['P13569']
cftr.update(t['pdb_id'].upper() for t in best if t['unp_start']<=312<=t['unp_end'])
vx7={x['pdb_id'].upper() for x in json.loads((cache/'VX7_pdb.json').read_text())['VX7']}
print('CFTR locus',len(cftr), sorted(cftr),'VX7',sorted(vx7))
cifs={p+'.cif':f'https://files.rcsb.org/download/{p}.cif' for p in sorted(cftr|vx7)}
urls.update(cifs)
get_all(cifs)
with (root/'sources.tsv').open('w') as f:
    print('file','bytes','sha256','url',sep='\t',file=f)
    for name,url in urls.items():
        data=(cache/name).read_bytes()
        print(name,len(data),hashlib.sha256(data).hexdigest(),url,sep='\t',file=f)
