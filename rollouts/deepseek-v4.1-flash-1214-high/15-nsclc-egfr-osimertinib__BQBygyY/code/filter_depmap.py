import csv, io, os, time, requests
from concurrent.futures import ThreadPoolExecutor
BASE='https://ndownloader.figshare.com/files/'
OUT='/app/analysis/raw'
genes=['EGFR (1956)','ERBB2 (2064)','KRAS (3845)','BRAF (673)','PIK3CA (5290)','MTOR (2475)','RB1 (5925)','TP53 (7157)']
def mutation():
    t=time.time(); n=0
    with requests.get(BASE+'51065732',stream=True,timeout=180) as r:
        r.raise_for_status(); r.encoding='utf-8'
        lines=(x.decode('utf-8') for x in r.iter_lines(chunk_size=1<<20) if x)
        reader=csv.reader(lines); header=next(reader); hi=header.index('HugoSymbol'); mi=header.index('ModelID')
        with open(OUT+'/depmap_egfr_mutations.csv','w',newline='') as f:
            w=csv.writer(f); w.writerow(header)
            for row in reader:
                if len(row)>max(hi,mi) and row[hi]=='EGFR': w.writerow(row); n+=1
    print('mutations',n,round(time.time()-t,1))
def effects():
    t=time.time(); n=0
    with requests.get(BASE+'51064667',stream=True,timeout=180) as r:
        r.raise_for_status(); r.encoding='utf-8'
        lines=(x.decode('utf-8') for x in r.iter_lines(chunk_size=1<<20) if x)
        reader=csv.reader(lines); header=next(reader); ix=[header.index(g) for g in genes]
        with open(OUT+'/depmap_selected_gene_effect.csv','w',newline='') as f:
            w=csv.writer(f); w.writerow(['ModelID']+genes)
            for row in reader:
                if len(row)>max(ix): w.writerow([row[0]]+[row[i] for i in ix]); n+=1
    print('effects',n,round(time.time()-t,1))
with ThreadPoolExecutor(max_workers=2) as ex:
    fs=[ex.submit(mutation),ex.submit(effects)]
    for f in fs:f.result()
