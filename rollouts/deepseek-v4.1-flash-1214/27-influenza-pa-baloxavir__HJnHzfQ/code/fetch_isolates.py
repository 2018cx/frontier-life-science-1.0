#!/usr/bin/env python3
"""Fetch a reproducible stratified random sample of full-length PA CDS from NCBI nuccore,
using ESearch/EFetch in batches and deduplicating by exact protein sequence.
"""
import sys, requests, json, random, time
sys.path.insert(0,'/app/analysis'); import netfetch
from Bio.Seq import Seq

def fetch_ids(term, n, seed):
    # NCBI returns a stable ID pool with retmax=10000 when no retstart paging is used.
    u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+requests.compat.urlencode({'db':'nuccore','term':term,'retmax':10000,'retmode':'json'})
    j=netfetch.fetch(u,timeout=90).json()['esearchresult']
    total=int(j['count']); allids=j.get('idlist',[])
    if not allids: return total,[]
    idxs=[round(k*(len(allids)-1)/(n-1)) for k in range(n)]
    return total,[(i,allids[i]) for i in idxs]

def pull_sequences(ids,use_tax=False):
    out={}
    for idx in range(0,len(ids),100):
        batch=[x[1] for x in ids[idx:idx+100]]
        u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+requests.compat.urlencode({'db':'nuccore','id':','.join(batch),'rettype':'gb','retmode':'text'})
        r=netfetch.fetch(u,timeout=120)
        text=r.content.decode('utf-8','replace')
        # parse GenBank records for PA CDS translation where complete / protein length 650+
        records=text.split('\n//')
        for rec in records:
            # locus/accession/title
            locus=''; acc=''; organism=''; title=''
            m=__import__('re').search(r'^LOCUS\s+(\S+)',rec,__import__('re').M); locus=m.group(1) if m else ''
            m=__import__('re').search(r'^ACCESSION\s+(\S+)',rec,__import__('re').M); acc=m.group(1) if m else locus
            m=__import__('re').search(r'^  ORGANISM\s+(.+)$',rec,__import__('re').M); organism=m.group(1).strip() if m else ''
            m=__import__('re').search(r'^  TITLE\s+(.+)$',rec,__import__('re').M); title=m.group(1).strip() if m else ''
            # parse CDS features for /gene="PA" and /translation=
            cds_blocks=__import__('re').split(r'\n\s+CDS\s+',rec)[1:]
            for blk in cds_blocks:
                if '/gene="PA"' not in blk and '/gene=PA' not in blk: continue
                mt=__import__('re').search(r'/translation="([^"]+)"',blk,__import__('re').S)
                if not mt: continue
                prot=''.join(mt.group(1).split())
                if len(prot)>=650:
                    out[prot]={'accession':acc,'organism':organism,'title':title,'protein':prot}
                    break
        print('pulled',idx+len(batch),'kept unique',len(out),flush=True)
    return out
for label,term in [
 ('H1N1','Influenza A virus[Organism] AND H1N1[All Fields] AND PA[Gene] AND 2000:2300[SLEN]'),
 ('H3N2','Influenza A virus[Organism] AND H3N2[All Fields] AND PA[Gene] AND 2000:2300[SLEN]'),
 ('BV','Influenza B virus[Organism] AND Victoria[All Fields] AND PA[Gene] AND 2000:2300[SLEN]')]:
    total,ids=fetch_ids(term,350,42)
    print(label,'total',total,'sampled windows',len(ids),flush=True)
    out=pull_sequences(ids)
    json.dump({'total_hits':total,'windows':ids,'sequences':out},open(f'/app/analysis/data/ncbi_pa_{label}_sample.json','w'))
    print(label,'FINAL unique full-length PA',len(out),flush=True)
