#!/usr/bin/env python3
import json
import time
from pathlib import Path
import requests

RAW=Path('/app/analysis/raw')
genes=['TNIK','COL1A1','COL1A2','COL3A1','FN1','ACTA2','TGFB1','MMP7','POSTN','SFTPC','PECAM1','GAPDH','ACTB','PPIA','RPLP0','EPCAM']
out={}
for gene in genes:
    p=RAW/f'{gene}_ensembl.json'
    if not p.exists():
        url=f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?content-type=application/json;expand=1'
        last=None
        for attempt in range(5):
            try:
                r=requests.get(url,timeout=30,headers={'User-Agent':'evidence-analysis/1.0'})
                r.raise_for_status(); p.write_text(r.text); break
            except Exception as e:
                last=e; time.sleep(1+attempt)
        else: raise last
    d=json.load(open(p)); out[gene]=d
    transcripts=[t.get('id') for t in d.get('transcript',[])]
    print(gene,d.get('id'),d.get('display_name'),d.get('biotype'),'transcripts',len(transcripts),'canonical',next((t.get('id') for t in d.get('transcript',[]) if t.get('canonical')==1),None))
(RAW/'gene_annotation_summary.json').write_text(json.dumps(out,indent=2))
