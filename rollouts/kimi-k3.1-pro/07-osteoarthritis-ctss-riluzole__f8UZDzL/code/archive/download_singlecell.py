import concurrent.futures
import pathlib
import gzip
import subprocess
import pandas as pd

root=pathlib.Path('/app/data/singlecell')
names=['C1','C2','C3']+[f'OA{i}-{j}' for i in range(1,9) for j in range(1,3)]
def one(name):
    (root/name).mkdir(parents=True,exist_ok=True)
    index=names.index(name)
    gsm=f'GSM{8072834+index}'
    d=root/name
    d.mkdir(exist_ok=True)
    for suffix in ['barcodes.tsv.gz','features.tsv.gz','matrix.mtx.gz']:
        dest=d/f'{name}_{suffix}'
        if dest.exists() and dest.stat().st_size>100:
            try:
                with gzip.open(dest) as f: f.read(5)
                continue
            except: pass
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8072nnn/{gsm}/suppl/{gsm}_{name}_{suffix}'
        result=subprocess.run(['curl','--silent','--show-error','--fail','--location','--connect-timeout','30','--max-time','900','--retry','3',url,'--output',str(dest)],capture_output=True,text=True)
        print(name,suffix,result.returncode,result.stderr[-300:],flush=True)
    return name
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
    list(executor.map(one,names))
print('DOWNLOAD LOOP DONE',flush=True)
