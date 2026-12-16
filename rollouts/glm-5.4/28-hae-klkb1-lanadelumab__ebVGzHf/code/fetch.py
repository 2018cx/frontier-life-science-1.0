#!/usr/bin/env python3
"""Retrieve raw public data. Every file is written under /app/data/raw with a log entry."""
import json, os, sys, time, hashlib, pathlib
import requests
ROOT=pathlib.Path('/app/data/raw'); ROOT.mkdir(parents=True,exist_ok=True)
LOG=pathlib.Path('/app/analysis/logs/fetch.log')
S=requests.Session(); S.headers.update({'User-Agent':'proof-rebuild/1.0 (analysis; contact: local)'})
def get(name,url,params=None,tries=6,timeout=90,mode='text'):
    p=ROOT/name; p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists() and p.stat().st_size>0:
        return p
    last=None
    for i in range(tries):
        try:
            r=S.get(url,params=params,timeout=timeout)
            if r.status_code==200:
                p.write_bytes(r.content)
                with LOG.open('a') as f: f.write(json.dumps({'t':time.strftime('%FT%TZ',time.gmtime()),'file':name,'url':r.url,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest()})+'\n')
                print('ok',name,len(r.content),flush=True); return p
            last=f'{r.status_code} {r.text[:200]}'
            print('http',name,r.status_code,flush=True)
        except Exception as e:
            last=repr(e); print('err',name,repr(e)[:160],flush=True)
        time.sleep(5+5*i)
    with LOG.open('a') as f: f.write(json.dumps({'t':time.strftime('%FT%TZ',time.gmtime()),'file':name,'url':url,'error':last})+'\n')
    return None
if __name__=='__main__':
    what=sys.argv[1]
    if what=='uniprot':
        accs={'KLKB1':'P03952','F2':'P00734','F7':'P08709','F9':'P00740','F10':'P00742','F11':'P03951','F12':'P00748','PROC':'P04070','CFB':'P00751','C2':'P05171','MASP1':'P48740','MASP2':'O00187','KLK1':'Q15460','KLK2':'P20157','KLK3':'P07288','HGFA':'Q04756','SERPING1':'P05155','KNG1':'P01042','PLG':'P00747','BDKRB2':'P30411','KLKB1_MOUSE':'P15968'}
        for k,a in accs.items():
            get(f'uniprot/{k}_{a}.fasta',f'https://rest.uniprot.org/uniprotkb/{a}.fasta')
            get(f'uniprot/{k}_{a}.json',f'https://rest.uniprot.org/uniprotkb/{a}.json')
    elif what=='pdb':
        for e in ['5JVY','5JVX','5JWY','5JWZ','6PFW','6PFZ','4D7N','4D7O','2ANW','5JXX']:
            get(f'pdb/{e}.cif',f'https://files.rcsb.org/download/{e}.cif')
        get('pdb/search_kallikrein.json','https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps({'query':{'type':'terminal','service':'full_text','parameters':{'value':'plasma kallikrein'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}})})
        get('pdb/search_lanadelumab.json','https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps({'query':{'type':'terminal','service':'full_text','parameters':{'value':'lanadelumab'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}})})
    elif what=='clinvar':
        for g in ['KLKB1','SERPING1','KNG1','PLG','F12']:
            get(f'clinvar/esearch_{g}.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':f'{g}[gene]','retmode':'json','retmax':1000})
    elif what=='gtex':
        for g in ['ENSG00000165244.13','ENSG00000165244.14','ENSG00000165244.15','ENSG00000165244.16']:
            get(f'gtex/expr_{g}.json','https://gtexportal.org/api/v2/expression/medianGeneExpression',params={'gencodeId':g,'datasetId':'gtex_v8'})
    elif what=='geo':
        for q in ['lanadelumab','DX-2930','kallikrein+bradykinin','hereditary+angioedema']:
            get(f'geo/esearch_{q.replace("+","_")}.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':200})
    elif what=='alphafold':
        for a in ['P03952','P00734','P00742','P00748']:
            get(f'alphafold/AF-{a}.pdb',f'https://alphafold.ebi.ac.uk/files/AF-{a}-F1-model_v4.pdb')
