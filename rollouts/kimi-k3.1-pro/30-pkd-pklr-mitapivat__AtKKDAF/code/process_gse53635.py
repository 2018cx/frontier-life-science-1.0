#!/usr/bin/env python3
from pathlib import Path
import tarfile,gzip,re,pandas as pd,json,hashlib,numpy as np
root=Path('/app');src=root/'data/raw/geo/GSE53635_RAW.tar';dest=root/'data/raw/geo/GSE53635_RAW';dest.mkdir(exist_ok=True)
with tarfile.open(src) as archive:
 names=archive.getnames();assert len(names)==15
 for n in names:
  assert not n.startswith('/') and '..' not in n
 archive.extractall(dest,filter='data')
for i,p in enumerate(sorted(dest.glob('*.xprs.txt.gz'))):
 print(p.name,p.stat().st_size)
 with gzip.open(p,'rt') as f:
  header=f.readline().strip();print('header',header)
  data=f.readline().strip();print('first',data)
  if i==0:columns=header
  assert f.readline()
# Read into a count-indexed table, selecting genes explicitly by transcript annotation.
frames=[]
for p in sorted(dest.glob('*.xprs.txt.gz')):
 df=pd.read_csv(p,sep='\t',compression='gzip')
 df['file']=p.name
 frames.append(df)
print('shape per-file',[x.shape for x in frames])
raw=pd.concat(frames,axis=0,ignore_index=True)
raw.to_parquet(root/'data/raw/geo/GSE53635_combined.parquet') if False else raw.to_csv(root/'data/raw/geo/GSE53635_combined.tsv.gz',sep='\t',index=False)
print('columns',raw.columns.tolist())
print('gene columns',[(c,raw[c].iloc[:4].tolist()) for c in raw.columns if 'gene' in c.lower() or 'locus' in c.lower() or 'transcript' in c.lower()])
# Use gene feature names if present; otherwise choose known numeric transcript identifiers.
for column in ['gene_id','locus','transcript_id','gene_short_name','tracking_id']:
 if column in raw:
  print('SELECT',column)
  print(raw.loc[raw[column].astype(str).str.contains('PKLR|PKM|GAPDH',case=False,na=False),[column]].drop_duplicates().to_string(index=False))
# Match Ensembl gene records to transcript aliases from annotation field via the manifest.
lookup=json.loads((root/'data/raw/ensembl/lookup.json').read_text())
print('ENSEMBL canonical',lookup['Transcript'][0]['id'])
# The raw xprs files retain gene annotations under locus. Parse available actual rows.
if 'gene_id' in raw:
 genes=raw[raw['gene_id'].astype(str).isin(['ENSG00000143627','PKLR','PKM','GAPDH'])]
 print('MATCHED',genes.iloc[:10].to_string())
# save feature summary per sample for all identifiers and specify expression definition in report
samplemap={}
metatext=(root/'data/raw/geo/GSE53635_series_matrix.txt.gz')
import gzip as gz
for line in gz.open(metatext,'rt'):
 if line.startswith('!Sample_title') or line.startswith('!Sample_geo_accession'):
  print(line.strip())
