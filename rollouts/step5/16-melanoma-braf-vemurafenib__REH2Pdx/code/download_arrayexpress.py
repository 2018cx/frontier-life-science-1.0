import json, pathlib, subprocess, requests
from urllib.parse import urlparse
for accession in ['E-GEOD-20051','E-GEOD-42872','E-GEOD-50649','E-GEOD-24862','E-MTAB-5511']:
    data=json.load(open(f'analysis/{accession}.json'))
    files=[]
    def walk(x):
        if isinstance(x,dict):
            if x.get('type')=='file': files.append(x)
            for value in x.values(): walk(value)
        elif isinstance(x,list):
            for value in x: walk(value)
    walk(data)
    outdir=pathlib.Path('data')/accession
    outdir.mkdir(parents=True,exist_ok=True)
    for entry in files:
        name=entry['path']
        if name.endswith(('.sdrf.txt','.idf.txt','_sample_table.txt')):
            dest=outdir/name
            if dest.exists() and dest.stat().st_size==entry['size']: continue
            head=requests.head(f'https://www.ebi.ac.uk/biostudies/files/{accession}/{name}',timeout=30)
            location=head.headers.get('location')
            if location:
                parsed=urlparse(location)
                url=parsed._replace(scheme='http').geturl()
            else:
                url=f'http://www.ebi.ac.uk/arrayexpress/files/{accession}/{name}'
            result=subprocess.run(['curl','--retry','5','--retry-all-errors','-L','--max-time','120','-sS',url,'-o',str(dest)])
            print(accession,name,result.returncode,dest.stat().st_size if dest.exists() else 0,flush=True)
