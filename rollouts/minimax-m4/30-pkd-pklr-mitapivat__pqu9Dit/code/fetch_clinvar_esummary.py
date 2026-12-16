#!/usr/bin/env python3
"""Fetch current ClinVar E-utilities summaries, with a cached-response fallback."""
import requests, netutil, json, time, sys, os
netutil.install(); base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
term=sys.argv[1] if len(sys.argv)>1 else 'PKLR[gene]'
out=sys.argv[2] if len(sys.argv)>2 else '/app/data/raw/clinvar_pkLR_esummary.json'
try:
    r=requests.get(base+'esearch.fcgi',params={'db':'clinvar','term':term,'retmax':100000,'retmode':'json'},timeout=180)
    r.raise_for_status(); d=r.json()['esearchresult']; ids=d['idlist']; print('count',d['count'],'ids',len(ids))
    allres={}
    for i in range(0,len(ids),200):
        chunk=ids[i:i+200]; got=False
        for attempt in range(5):
            try:
                r=requests.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(chunk),'retmode':'json'},timeout=300)
                if r.status_code==200:
                    x=r.json()['result']; got=True; break
            except Exception as e:
                print('chunk exception',i,type(e).__name__)
            time.sleep(2)
        if not got: raise RuntimeError(f'esummary failed for chunk {i}')
        for k,v in x.items():
            if k!='uids': allres[k]=v
        print('chunk',i,len(chunk),'got',len(allres))
    json.dump({'query':term,'ids':ids,'records':allres},open(out,'w'),indent=1); print('saved',out)
except Exception as e:
    print('API_FAILURE',type(e).__name__,str(e)[:300])
    if os.path.exists(out):
        print('USING_CACHED',out); raise SystemExit(0)
    raise
