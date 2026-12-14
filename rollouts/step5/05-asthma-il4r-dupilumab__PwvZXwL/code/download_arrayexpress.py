import json, subprocess, concurrent.futures
from pathlib import Path
ids=['E-GEOD-18010','E-GEOD-26476']
for accession in ids:
    data=json.load(open(f'/app/analysis/{accession}.study.json'))
    files=[]
    def walk(x):
        if isinstance(x,dict):
            def collect_files(value):
                if isinstance(value, list):
                    for item in value: collect_files(item)
                elif isinstance(value, dict) and value.get('path','').endswith('_sample_table.txt'):
                    files.append(value['path'])
            collect_files(x.get('files', []))
            for v in x.values(): walk(v)
        elif isinstance(x,list):
            for v in x: walk(v)
    walk(data.get('section',{}))
    outdir=Path('/app/data/arrayexpress')/accession
    outdir.mkdir(parents=True,exist_ok=True)
    def get(path):
        dest=outdir/path
        cmd=['curl','--http1.1','--retry','8','--retry-all-errors','--connect-timeout','20','-fsSL',
             f'https://www.ebi.ac.uk/biostudies/files/{accession}/{path}','-o',str(dest)]
        subprocess.run(cmd,check=True)
        return path,dest.stat().st_size
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        for path,size in pool.map(get,sorted(set(files))):
            print(accession,path,size,flush=True)
