#!/usr/bin/env python3
from pathlib import Path
import requests,time
RAW=Path('/app/analysis/raw')
genes=['TNIK','COL1A1','COL1A2','COL3A1','FN1','ACTA2','TGFB1','MMP7','POSTN','SFTPC','PECAM1','GAPDH','ACTB','PPIA','RPLP0','EPCAM']
for gene in genes:
 p=RAW/f'{gene}_uniprot.tsv'
 if p.exists() and p.stat().st_size>100: continue
 params={'query':f'gene:{gene} AND organism_id:9606','format':'tsv','fields':'accession,id,gene_names,protein_name,length,xref_refseq,xref_ensembl,xref_embl'}
 last=None
 for attempt in range(5):
  try:
   r=requests.get('https://rest.uniprot.org/uniprotkb/search',params=params,timeout=30,headers={'User-Agent':'evidence-analysis/1.0'})
   r.raise_for_status(); p.write_text(r.text); break
  except Exception as e: last=e; time.sleep(1+attempt)
 else: raise last
 print(gene,len(p.read_text().splitlines())-1)
