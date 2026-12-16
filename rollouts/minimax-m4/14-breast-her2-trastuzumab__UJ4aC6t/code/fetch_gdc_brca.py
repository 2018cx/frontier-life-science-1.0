#!/usr/bin/env python3
"""Fetch TCGA-BRCA primary-tumour RNA-seq and DNAcopy segment metadata from GDC.
Only selected rows are retained from the RNA-seq files (the files are otherwise
~4 MB each); segment files are parsed for the ERBB2 locus."""
import os, sys, json, time, hashlib, concurrent.futures as cf
sys.path.insert(0, os.path.dirname(__file__))
import netutil  # patches DNS
import requests
import pandas as pd

OUT = os.path.dirname(__file__)
CACHE = os.path.join(OUT, 'gdc_cache'); os.makedirs(CACHE, exist_ok=True)
API='https://api.gdc.cancer.gov'

def query(filters, fields, size=2000):
    params={'filters':json.dumps(filters),'fields':fields,'size':size,'format':'JSON'}
    r=requests.get(API+'/files',params=params,timeout=120); r.raise_for_status()
    d=r.json()['data']; hits=d['hits']
    # paginate if needed
    while d['pagination']['from']+len(hits) < d['pagination']['total']:
        params['from']=d['pagination']['from']+len(hits)
        rr=requests.get(API+'/files',params=params,timeout=120); rr.raise_for_status(); dd=rr.json()['data']; hits += dd['hits']; d=dd
    return hits

rna_filters={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-BRCA"]}},
 {"op":"in","content":{"field":"data_type","value":["Gene Expression Quantification"]}},
 {"op":"in","content":{"field":"analysis.workflow_type","value":["STAR - Counts"]}},
 {"op":"in","content":{"field":"cases.samples.sample_type","value":["Primary Tumor"]}}]}
rna_fields='file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type'
cnv_filters={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-BRCA"]}},
 {"op":"in","content":{"field":"data_type","value":["Copy Number Segment"]}},
 {"op":"in","content":{"field":"analysis.workflow_type","value":["DNAcopy"]}},
 {"op":"in","content":{"field":"cases.samples.sample_type","value":["Primary Tumor"]}}]}
cnv_fields='file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type'

print('querying GDC metadata',flush=True)
rna=query(rna_filters,rna_fields); cnv=query(cnv_filters,cnv_fields)
json.dump({'rna':rna,'cnv':cnv},open(os.path.join(OUT,'gdc_brca_metadata.json'),'w'),indent=1)
print('rna',len(rna),'cnv',len(cnv),flush=True)

GENES=['ERBB2','ERBB3','ERBB4','EGFR','PIK3CA','AKT1','PTEN','MAPK1','SRC','GRB2','SHC1','KRAS','BRAF','ERBB2IP','STARD3','PGAP3','MIEN1']
GENES=set(GENES)
# ERBB2 GRCh38 coordinates (Ensembl/GENCODE; broad interval used for overlap)
CHR='17'; START=39688000; END=39728000

def get_bytes(fid):
    fn=os.path.join(CACHE,fid+'.bin')
    if os.path.exists(fn) and os.path.getsize(fn)>0:
        return open(fn,'rb').read()
    for attempt in range(5):
        try:
            r=requests.get(API+'/data/'+fid,timeout=180)
            if r.status_code==200:
                open(fn,'wb').write(r.content); return r.content
            err=f'{r.status_code} {r.text[:200]}'
        except Exception as e: err=repr(e)
        time.sleep(1+attempt)
    raise RuntimeError('download failed '+fid+' '+err)

def parse_rna(h):
    b=get_bytes(h['file_id'])
    # file is plain TSV
    text=b.decode('utf-8',errors='replace')
    rows=[]; header=None
    for line in text.splitlines():
        if line.startswith('#') or not line.strip(): continue
        if header is None:
            header=line.split('\t'); continue
        p=line.split('\t')
        if len(p)<3: continue
        if p[1] in GENES:
            d={'case_id':h['cases'][0]['case_id'],'submitter_id':h['cases'][0]['submitter_id'],
               'sample_id':h['cases'][0].get('samples',[{}])[0].get('submitter_id'),'file_id':h['file_id'],'gene_name':p[1],'gene_id':p[0]}
            for k,v in zip(header[3:],p[3:]): d[k]=v
            rows.append(d)
    return rows

def parse_cnv(h):
    b=get_bytes(h['file_id']); text=b.decode('utf-8',errors='replace')
    rows=[]; header=None
    for line in text.splitlines():
        if not line.strip(): continue
        p=line.split('\t')
        if header is None:
            header=p; continue
        if len(p)<6: continue
        chrom=str(p[1]).replace('chr','')
        try: s=int(p[2]); e=int(p[3]); m=float(p[5])
        except Exception: continue
        if chrom!=CHR: continue
        ov=max(0,min(e,END)-max(s,START))
        if ov>0:
            rows.append({'case_id':h['cases'][0]['case_id'],'submitter_id':h['cases'][0]['submitter_id'],
                         'sample_id':h['cases'][0].get('samples',[{}])[0].get('submitter_id'),'file_id':h['file_id'],
                         'chrom':chrom,'start':s,'end':e,'num_probes':p[4],'segment_mean':m,'overlap_bp':ov})
    return rows

if __name__=='__main__':
    rna_rows=[]; cnv_rows=[]; failed=[]
    def one_rna(h):
        try: return parse_rna(h)
        except Exception as e:
            failed.append(('rna',h['file_id'],repr(e))); return []
    def one_cnv(h):
        try: return parse_cnv(h)
        except Exception as e:
            failed.append(('cnv',h['file_id'],repr(e))); return []
    with cf.ThreadPoolExecutor(max_workers=20) as ex:
        futs=[ex.submit(one_rna,h) for h in rna]
        for i,f in enumerate(cf.as_completed(futs),1):
            rna_rows.extend(f.result())
            if i%100==0: print('rna',i,'/',len(rna),flush=True)
    with cf.ThreadPoolExecutor(max_workers=20) as ex:
        futs=[ex.submit(one_cnv,h) for h in cnv]
        for i,f in enumerate(cf.as_completed(futs),1):
            cnv_rows.extend(f.result())
            if i%100==0: print('cnv',i,'/',len(cnv),flush=True)
    pd.DataFrame(rna_rows).to_csv(os.path.join(OUT,'gdc_brca_rna_selected.tsv'),sep='\t',index=False)
    pd.DataFrame(cnv_rows).to_csv(os.path.join(OUT,'gdc_brca_cnv_erbb2_segments.tsv'),sep='\t',index=False)
    json.dump(failed,open(os.path.join(OUT,'gdc_brca_failed.json'),'w'),indent=1)
    print('done rna rows',len(rna_rows),'cnv rows',len(cnv_rows),'failed',len(failed),flush=True)
