#!/usr/bin/env python3
import sys,os,re,gzip,io,csv,time,json,statistics
sys.path.insert(0,'/app/analysis');import dnsfix;dnsfix.install()
import requests,numpy as np
from scipy.stats import mannwhitneyu
from pathlib import Path
outdir=Path('/app/data/raw/magnet_GSE141910');outdir.mkdir(parents=True,exist_ok=True)
meta={}
with gzip.open('/app/data/raw/GSE141910_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!Sample_title'): title=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
  elif line.startswith('!Sample_characteristics_ch1') and 'etiology:' in line: etiology=[x.strip('"').replace('etiology: ','') for x in line.rstrip().split('\t')[1:]]
for s,e in zip(title,etiology):meta[s]=e
print('labels', {e:list(meta.values()).count(e) for e in sorted(set(meta.values()))},flush=True)
rows=[x.strip().split('\t') for x in open('/app/data/raw/GSE141910_filelist.txt') if x.startswith('File\t')]
targets={'ENSG00000140675':'SLC5A2','ENSG00000100170':'SLC5A1','ENSG00000175206':'NPPA','ENSG00000120937':'NPPB'}
resfile=outdir/'key_gene_expression.json'; recs=json.load(open(resfile)) if resfile.exists() else []
done={s for s,v in recs}
for r in rows:
 label=r[1].split('_')[1].replace('.csv.gz','');gsm=r[1].split('_')[0]
 if label in done:continue
 p=outdir/r[1];url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{r[1]}'
 ok=False
 for a in range(4):
  try:
   x=requests.get(url,timeout=30)
   if x.ok:p.write_bytes(x.content);ok=True;break
   if x.status_code==404:break
  except Exception as e:time.sleep(1)
 if not ok:print('FAIL',r[1],flush=True);continue
 try:
  txt=gzip.decompress(p.read_bytes()).decode();vals={}
  for line in txt.splitlines()[1:]:
   parts=next(csv.reader([line]))
   if len(parts)>=2 and parts[0] in targets:vals[targets[parts[0]]]=float(parts[1])
  if vals:recs.append([label,vals]);done.add(label)
  else:print('EMPTY',label,flush=True)
 except Exception as e:print('PARSEFAIL',label,e,flush=True)
 if len(recs)%25==0:json.dump(recs,open(resfile,'w'));print('progress',len(recs),flush=True)
json.dump(recs,open(resfile,'w'));print('downloaded',len(recs),'with labels',sum(x[0] in meta for x in recs),flush=True)
for grp in ['Non-Failing Donor','Dilated cardiomyopathy (DCM)']:print(grp,sum(1 for s,v in recs if meta.get(s)==grp),flush=True)
stats={}
for gene in targets.values():
 a=[v[gene] for s,v in recs if meta.get(s)=='Non-Failing Donor' and gene in v]
 b=[v[gene] for s,v in recs if meta.get(s)=='Dilated cardiomyopathy (DCM)' and gene in v]
 u,p=mannwhitneyu(a,b,alternative='two-sided');d={'donor_n':len(a),'donor_median':statistics.median(a),'dcm_n':len(b),'dcm_median':statistics.median(b),'u':float(u),'mwu_p':float(p),'delta_median':statistics.median(b)-statistics.median(a)}
 stats[gene]=d;print(gene,d,flush=True)
json.dump(stats,open('/app/analysis/tables/magnet_hfref_stats.json','w'),indent=2)
