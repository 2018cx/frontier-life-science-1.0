#!/usr/bin/env python3
import sys, json, os, time
sys.path.insert(0,'/app/analysis')
import dnsfix; dnsfix.install()
import requests
from pathlib import Path
OUT=Path('/app/data/raw'); OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session(); S.headers.update({'User-Agent':'evidence-rebuild/1.0 (research analysis)'})
def get(url, path, params=None, timeout=60):
    r=S.get(url,params=params,timeout=timeout)
    print(r.status_code,len(r.content),path,url)
    r.raise_for_status(); Path(path).write_bytes(r.content); return r

# UniProt reviewed human sequences
get('https://rest.uniprot.org/uniprotkb/P31639.json',OUT/'uniprot_P31639.json')
get('https://rest.uniprot.org/uniprotkb/P11166.json',OUT/'uniprot_P11166.json')
get('https://rest.uniprot.org/uniprotkb/P31639.fasta',OUT/'uniprot_P31639.fasta')
get('https://rest.uniprot.org/uniprotkb/P11166.fasta',OUT/'uniprot_P11166.fasta')
# GTEx gene identity
for gene,path in [('SLC5A2','gtex_gene_SLC5A2.json'),('SLC5A1','gtex_gene_SLC5A1.json')]:
    try: get('https://gtexportal.org/api/v2/reference/gene',OUT/path,params={'geneId':gene,'datasetId':'gtex_v10'})
    except Exception as e: print('GTEX GENE FAIL',e)
# RCSB structure searches for target and ligand
q1={'query':{'type':'terminal','service':'full_text','parameters':{'value':'P31639 SGLT2'}},'return_type':'entry','request_options':{'paginate':{'rows':100,'start':0}}}
r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q1,timeout=60); print('rcsb P31639',r.status_code,len(r.content)); (OUT/'rcsb_search_SLC5A2.json').write_bytes(r.content)
q2={'query':{'type':'terminal','service':'full_text','parameters':{'value':'dapagliflozin'}},'return_type':'entry','request_options':{'paginate':{'rows':100,'start':0}}}
r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q2,timeout=60); print('rcsb dapa',r.status_code,len(r.content)); (OUT/'rcsb_search_dapagliflozin.json').write_bytes(r.content)
q3={'query':{'type':'terminal','service':'full_text','parameters':{'value':'P11166 SGLT1'}},'return_type':'entry','request_options':{'paginate':{'rows':100,'start':0}}}
r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q3,timeout=60); print('rcsb P11166',r.status_code,len(r.content)); (OUT/'rcsb_search_SLC5A1.json').write_bytes(r.content)
# GTEx API samples
for u,path,params in [
 ('https://gtexportal.org/api/v2/version',OUT/'gtex_version.json',None),
 ('https://gtexportal.org/api/v2/dataset/tissueSiteDetail',OUT/'gtex_tissues.json',{'datasetId':'gtex_v10'}),
]:
 try: get(u,OUT/path,params=params)
 except Exception as e: print('GTEX FAIL',path,e)
