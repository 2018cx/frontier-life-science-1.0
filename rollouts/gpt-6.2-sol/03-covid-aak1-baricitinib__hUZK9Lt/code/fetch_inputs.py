"""Download public inputs used by the report. Run maxquant.py after this script."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
import time

p = Path(__file__).parent / 'raw'
p.mkdir(exist_ok=True)
geo = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'
pride = 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2017/12/PXD005336/'
files = {
    'aak1_structures.txt': 'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/Q2M2I8',
    'pdbe_comp.txt': 'https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/3JW',
    'ccd.txt': 'https://files.rcsb.org/ligands/download/3JW.cif',
    'baricitinib_identity.txt': 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44205240/property/Title,MolecularFormula,InChIKey,SMILES/JSON',
    'Baricitinib_supplement_final.csv': pride + 'Baricitinib_supplement_final.csv',
    'baricitinib_zip_tail.bin': pride + 'Baricitinib_txt.zip',
}
for acc, section, name in [
    ('GSE152075','suppl','raw_counts_GEO.txt.gz'),
    ('GSE152075','matrix','series_matrix.txt.gz'),
    ('GSE175666','suppl','Supplementary_Data_3_Calu-3_KO_Gattinara_Goujon.xlsx'),
    ('GSE175666','suppl','Supplementary_Data_5_Caco-2-ACE2_KO_Brunello_Goujon.xlsx'),
    ('GSE197962','suppl','sgRNA_counts.txt.gz'),
    ('GSE237122','suppl','IGROV1-Brunello-CRISPR.tsv.gz'),
    ('GSE237122','matrix','series_matrix.txt.gz'),
]:
    filename = f'{acc}_{name}'
    files[filename] = geo + f'{acc[:-3]}nnn/{acc}/{section}/{filename}'
for i in '4w9x 4wsq 5l4q 5te0 6vn8 6wto 8gmc 8gmd 9qb5'.split():
    files[i+'.cif'] = f'https://files.rcsb.org/download/{i}.cif'

def download(pair):
    name, url = pair
    if (p/name).is_file(): return
    tail = name.endswith('_tail.bin')
    headers = {'Range':'bytes=-65536'} if tail else {}
    for attempt in range(6):
        try:
            with requests.get(url, headers=headers, stream=True, timeout=30) as r:
                r.raise_for_status()
                if tail and r.status_code != 206:
                    raise ValueError('No HTTP partial response for ZIP directory')
                data = r.content
            if tail and len(data)!=65536: raise ValueError('Incorrect ZIP tail length')
            (p/name).write_bytes(data)
            print(name,len(data),flush=True)
            return
        except (requests.RequestException, ValueError) as e:
            if attempt==5: raise
            print(name,e,flush=True)
            time.sleep(1+attempt)

with ThreadPoolExecutor(max_workers=6) as ex:
    list(ex.map(download,files.items()))
