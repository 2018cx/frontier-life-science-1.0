import sys, os, re, time
sys.path.insert(0,'/app/analysis/scripts')
import dnsfix, requests
ids=sys.argv[1:]
for acc in ids:
    n=acc[3:]
    prefix=n[:-3]+'nnn'
    base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{prefix}/GSE{n}/'
    for sub in [f'matrix/{acc}_series_matrix.txt.gz','suppl/']:
        r=requests.get(base+sub,timeout=300)
        fn=f'/app/analysis/raw/geo/{acc}_'+sub.replace('/','_')
        os.makedirs(os.path.dirname(fn),exist_ok=True)
        open(fn,'wb').write(r.content)
        print(acc,sub,r.status_code,len(r.content),flush=True)
