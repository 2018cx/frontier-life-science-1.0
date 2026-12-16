from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
import time
import requests

ROOT = Path(__file__).resolve().parent / 'raw'
ROOT.mkdir(exist_ok=True)

def fetch(name, url):
    path = ROOT / name
    if path.exists():
        return name, path.stat().st_size, 'cached'
    for i in range(3):
        try:
            response = requests.get(url, timeout=14)
            response.raise_for_status()
            path.write_bytes(response.content)
            return name, len(response.content), response.status_code
        except requests.RequestException as exc:
            if i == 2 or (exc.response is not None and exc.response.status_code == 404):
                return name, 0, str(exc)
            time.sleep(1)

if __name__ == '__main__':
    pdbs = ['6fs6','6fs8','2w69','4wsa','5fml']
    jobs = [(f'{p}.cif', f'https://files.rcsb.org/download/{p.upper()}.cif') for p in pdbs]
    for p in pdbs[:2]:
        jobs.extend([(f'{p}-sf.cif.gz', f'https://files.rcsb.org/download/{p}-sf.cif.gz'),
                     (f'{p}_validation.xml.gz', f'https://files.wwpdb.org/pub/pdb/validation_reports/{p[1:3]}/{p}/{p}_validation.xml.gz')])
    for name in ('baloxavir','baloxavir marboxil'):
        jobs.append((f'{name.replace(" ","_")}.sdf',f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/SDF?record_type=2d'))
    jobs.append(('E4Z.cif', 'https://files.rcsb.org/ligands/download/E4Z.cif'))
    for name,taxon in [('a','11320'),('b','11520')]:
        params = {'query':f'(taxonomy_id:{taxon}) AND (gene_exact:PA) AND (reviewed:true) AND (length:[690 TO 740])','format':'fasta','size':500,'includeIsoform':'false'}
        jobs.append((f'pa_{name}_reviewed.fasta', 'https://rest.uniprot.org/uniprotkb/search?'+urlencode(params)))
    for accession in ['Q9QLI5', 'Q9QLI4', 'Q5V8Z9']:
        jobs.append((f'{accession}.fasta', f'https://rest.uniprot.org/uniprotkb/{accession}.fasta'))
    jobs += [(f'{n}.json', f'https://clinicaltrials.gov/api/v2/studies/{n}') for n in ('NCT02954354','NCT02949011')]
    with ThreadPoolExecutor(12) as pool:
        for result in pool.map(lambda job: fetch(*job), jobs):
            print(*result)
