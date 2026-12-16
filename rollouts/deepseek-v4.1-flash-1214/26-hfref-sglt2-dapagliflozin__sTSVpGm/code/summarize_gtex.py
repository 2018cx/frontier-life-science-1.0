#!/usr/bin/env python3
import gzip,glob,os,csv,statistics,math,json
from pathlib import Path
rows=[]; samples={}
for path in sorted(glob.glob('/app/data/raw/gtex_v10_tpm/*.gct.gz')):
 tissue=os.path.basename(path).replace('.gct.gz','')
 with gzip.open(path,'rt') as f:
  f.readline(); header=f.readline().rstrip().split('\t'); sids=header[2:]
  for line in f:
   p=line.rstrip().split('\t')
   if p[1] in {'SLC5A2','SLC5A1','NPPA','NPPB'}:
    vals=[float(x) for x in p[2:]]
    rows.append({'tissue':tissue,'gene':p[1],'ensembl':p[0],'n':len(vals),'median_tpm':statistics.median(vals),'mean_tpm':statistics.fmean(vals),'detect_gt_0.1':sum(x>0.1 for x in vals),'max_tpm':max(vals)})
with open('/app/analysis/tables/gtex_v10_key_tissues.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for r in rows: print(','.join(str(r[k]) for k in ['tissue','gene','n','median_tpm','mean_tpm','detect_gt_0.1','max_tpm']))
# Parse median all-tissue GCT
with gzip.open('/app/data/raw/gtex_v10_median_tpm.gct.gz','rt') as f:
 version=f.readline().strip(); hdr=f.readline().rstrip().split('\t'); tissues=hdr[2:]
 with open('/app/analysis/tables/gtex_v10_gene_median_tpm.csv','w',newline='') as g:
  w=csv.writer(g);w.writerow(['gene','ensembl']+tissues)
  for line in f:
   p=line.rstrip().split('\t')
   if p[1] in {'SLC5A2','SLC5A1','NPPA','NPPB'}:w.writerow([p[1],p[0]]+p[2:])
print('\nAll-tissue SLC5A2/SLC5A1 medians:')
for line in gzip.open('/app/data/raw/gtex_v10_median_tpm.gct.gz','rt'):
 p=line.rstrip().split('\t')
 if p[0] in {'SLC5A2','SLC5A1'}: print(p[0],list(zip(tissues,p[2:])))
