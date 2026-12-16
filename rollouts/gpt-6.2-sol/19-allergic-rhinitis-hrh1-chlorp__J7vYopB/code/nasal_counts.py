import csv
from collections import defaultdict
import gzip
import io
import os
from pathlib import Path
import re
import sys

import numpy as np
from scipy.io import mmread

archive = Path(sys.argv[1]); fd = os.open(archive,os.O_RDONLY)
samples = defaultdict(dict)
position = 0
for row in csv.reader(open('ar_files.txt'),delimiter='\t'):
    if row[0] != 'File': continue
    name, size = row[1], int(row[3]); start = position+512; end=start+size
    position = 512*((end+511)//512)
    if not os.pread(fd,100,start-512).startswith(name.encode()): continue
    if os.lseek(fd,start,os.SEEK_HOLE)<end: continue
    samples[name[:10]][name.rsplit('_',1)[1].split('.')[0]]=(start,size)

sets = {'endothelial':['PECAM1','VWF','CDH5','KDR','CLDN5'], 'epithelial':['EPCAM','KRT8','KRT18'],
        'neuronal':['SNAP25','SYT1','RBFOX3','TUBB3','PRPH'], 'mast':['TPSAB1','TPSB2','KIT','MS4A2']}
targets = ['HRH1','HRH2','HRH3','HRH4','HDC']
markers = set(sum(sets.values(),[]) + targets)
selected_samples = set(sys.argv[2:]) or set(samples)
for gsm, files in sorted(samples.items()):
    if gsm not in selected_samples: continue
    if not {'features','matrix','barcodes'} <= files.keys(): continue
    def read_member(kind):
        return gzip.GzipFile(fileobj=io.BytesIO(os.pread(fd,files[kind][1],files[kind][0])))
    name = re.search(r'!Sample_title = (.*)',Path(gsm+'.txt').read_text())[1]
    with read_member('features') as chunks:
        genes=[l.decode().rstrip('\n').split('\t')[1] for l in chunks]
    with read_member('barcodes') as chunks:
        cells=[l.decode().strip() for l in chunks]
    with read_member('matrix') as chunks:
        counts = mmread(chunks).tocsr()
    assert counts.shape==(len(genes),len(cells)) and len(cells)==len(set(cells))
    raw = {g:np.asarray(counts[np.where(np.array(genes)==g)[0],:].sum(axis=0)).ravel() for g in markers}
    expression = {g:k>0 for g,k in raw.items()}
    print(gsm,name,'cells',len(cells),'median totals',np.median(np.asarray(counts.sum(axis=0))), 'genes',len(genes),flush=True)
    for lineage, geneset in [('all',[]),*sets.items()]:
        tag_hits = sum(expression[g].astype(int) for g in geneset) if geneset else np.ones(len(cells),dtype=int)
        for n in ([2,3] if geneset else [1]):
            select = tag_hits >= n
            print(lineage,n,'cells',int(select.sum()),'detection', {g:int((select & expression[g]).sum()) for g in targets},flush=True)
    print('marker detection', {g:int(expression[g].sum()) for g in sorted(markers)},flush=True)
    np.savez_compressed(gsm+'_selected_counts.npz',barcode=np.asarray(cells), total_umi=np.asarray(counts.sum(axis=0)).ravel(), **raw)
