#!/usr/bin/env python3
import sys, requests, time, json
sys.path.insert(0,'/app/analysis'); import netfetch

def fetch_stream(label,tax):
    q=f'(taxonomy_id:{tax}) AND (gene:PA OR protein_name:PA OR protein_name:"Polymerase acidic protein" OR protein_name:"Polymerase acidic")'
    fields='accession,id,protein_name,gene_names,organism_name,organism_id,length,reviewed,sequence'
    url='https://rest.uniprot.org/uniprotkb/search?'+requests.compat.urlencode({'query':q,'format':'tsv','size':500,'fields':fields})
    n=0; rows=[]
    session=requests.Session()
    while url:
        r=session.get(url,timeout=90,headers={'User-Agent':'Mozilla/5.0 scientific-data-reanalysis'})
        r.raise_for_status()
        lines=r.text.splitlines(); hdr=lines[0].split('\t')
        for line in lines[1:]:
            parts=line.split('\t'); rows.append(dict(zip(hdr,parts))); n+=1
        link=r.headers.get('link',''); url=link.split('<',1)[1].split('>',1)[0] if 'rel="next"' in link else None
        print(label,'fetched',n,'total',r.headers.get('x-total-results'),flush=True)
    out=f'/app/analysis/data/uniprot_pa_{label}_all.json'
    json.dump(rows,open(out,'w'))
    print('WROTE',out,len(rows))
for label,tax in [('A','11320'),('B','11520')]: fetch_stream(label,tax)
