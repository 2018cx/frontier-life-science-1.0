#!/usr/bin/env python3
import requests,sys,time
from netutil import get
out=sys.argv[1]; query=sys.argv[2]
fields='accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,length,sequence,ft_domain,ft_act_site,ft_binding,ft_site,version,date_modified'
url='https://rest.uniprot.org/uniprotkb/search'
params={'query':query,'format':'tsv','fields':fields,'size':500}
rows=[]; cursor=None
while True:
    if cursor: params['cursor']=cursor
    r=get(url,params=params)
    text=r.text
    if not rows: rows.append(text.splitlines()[0])
    rows.extend(text.splitlines()[1:])
    link=r.headers.get('Link','')
    cursor=None
    if 'rel="next"' in link:
        cursor=link.split('cursor=')[1].split('&')[0].split('>')[0].strip('"')
    if not cursor: break
    print('rows',len(rows)-1,'cursor',cursor[:20],flush=True)
open(out,'w').write('\n'.join(rows)+'\n')
print('done',out,len(rows)-1)
