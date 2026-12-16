import csv
import gzip
import io
from pathlib import Path
import tarfile
import sys

import numpy as np

markers = {
    'blood endothelium': ['PECAM1','VWF','CDH5','KDR','CLDN5'],
    'perivascular': ['RGS5','PDGFRB','ACTA2','TAGLN'],
    'immune': ['PTPRC','LST1','CD3D'],
    'epithelium': ['EPCAM','KRT8','KRT18'],
}
targets = ['HRH1','HRH2','HRH3','HRH4','HDC']
required = set(targets + sum(markers.values(), []))


def read_sample(file):
    seen = {}
    truncated = False
    with gzip.GzipFile(fileobj=file) as binary, io.TextIOWrapper(binary) as text:
        reader = csv.reader(text)
        header = next(reader)
        try:
            for row in reader:
                if row[0] in required:
                    assert len(row) == len(header), (row[0],len(row),len(header))
                    seen[row[0]] = np.array(row[1:], dtype=float)
                    if required <= seen.keys(): break
        except (EOFError, tarfile.ReadError):
            truncated = True
    return len(header)-1, seen, truncated


archive = Path(sys.argv[1]); gene_summary=[]
with tarfile.open(archive) as data:
    try:
        for member in data:
            if not member.name.startswith(tuple(f'GSM627689{i}_' for i in range(2,6))): continue
            n, seen, truncated = read_sample(data.extractfile(member))
            print(member.name, 'available cells', n,'rows extracted', sorted(seen),'truncated',truncated,flush=True)
            present = lambda g: seen[g] > 0
            if not {'HRH1','KDR','VWF'} <= seen.keys(): continue
            available_endo = [g for g in markers['blood endothelium'] if g in seen]
            print('Available endothelial markers',available_endo)
            endo = np.sum([present(g) for g in available_endo], axis=0)
            for label, select in [('all sorted',np.ones(n,dtype=bool)),('>=2 EC markers',endo>=2),('>=3 EC markers',endo>=3),('<=1 EC marker',endo<=1)]:
                print(label,int(select.sum()), {g:int((select & present(g)).sum()) for g in targets if g in seen},flush=True)
            for mark in ['HRH1', *sum(markers.values(),[])]:
                if mark in seen: print(mark, int(present(mark).sum()),flush=True)
            ready = {'barcode': np.arange(n)} | seen
            np.savez_compressed(member.name.split('_')[0]+'_selected_rows.npz', **ready)
    except tarfile.ReadError as e:
        print('Incomplete tar after available rows:',e)
