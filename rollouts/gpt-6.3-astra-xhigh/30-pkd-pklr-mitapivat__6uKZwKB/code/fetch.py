from pathlib import Path
import requests, time
import concurrent.futures as cf
from hashlib import sha256
base=Path(__file__).resolve().parents[1]
raw=base/'data/raw'
tab=base/'analysis/tables'

def get(name,url):
    path=raw/name
    if not path.exists():
        for i in range(3):
            try:
                r=requests.get(url,timeout=60)
                r.raise_for_status()
                if not r.content: raise ValueError("Empty download: "+url)
                path.write_bytes(r.content)
                break
            except Exception:
                if i==2: raise
                time.sleep(1)
        with open(tab/'fetch.tsv','a') as log: print(name,sha256(r.content).hexdigest(),url,sep='\t',file=log)
    return path

def many(f,items,n=6):
    with cf.ThreadPoolExecutor(n) as pool:
        jobs={pool.submit(f,i):i for i in items}
        for job in cf.as_completed(jobs):
            try: yield job.result()
            except Exception as e: print('failed',jobs[job],str(e)[:170])

if __name__=='__main__':
    import json,gemmi
    def survey(i):
        # Read only sequence, component and method data; do not use titles/citations.
        d=gemmi.cif.read(str(get(i+'.cif.gz',f'https://files.rcsb.org/download/{i.upper()}.cif.gz'))).sole_block()
        s=d.find_values('_entity_poly.pdbx_seq_one_letter_code_can')[0].strip('\n;').replace('\n','')
        comp=' '.join(row[0]+':'+row[1].strip("'") for row in d.find('_chem_comp.', ['id','formula','type']) if 'peptide' not in row[2].lower() and row[0]!='HOH')
        return i,len(s),s[:20],comp
    entries=json.load(open(get('p30613_pdb.json','https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P30613')))['P30613']
    ids=sorted({x['pdb_id'] for x in entries})
    with open(tab/'pdb_survey.tsv','w') as out:
        for res in many(survey,ids):
            print(*res,sep='\t',file=out,flush=True)
            if 'C24 ' in res[-1] or res[1]>545: print(res,flush=True)
