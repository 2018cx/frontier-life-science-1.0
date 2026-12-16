#!/usr/bin/env python3
import json,sys,time,xml.etree.ElementTree as ET
from netutil import get
st=sys.argv[1]
rows=json.load(open(f'ena/metadata/{st}_read_runs.json'))
ids=sorted(set(r['sample_accession'] for r in rows))
out=[]
for i in range(0,len(ids),100):
    batch=ids[i:i+100]
    r=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'biosample','id':','.join(batch),'retmode':'xml'})
    root=ET.fromstring(r.content)
    for b in root.findall('BioSample'):
        attrs={a.get('attribute_name') or a.get('harmonized_name'):''.join(a.itertext()) for a in b.findall('./Attributes/Attribute')}
        out.append(dict(accession=b.get('accession'),sample_name=next((x.text for x in b.findall('./Ids/Id') if x.get('db_label')=='Sample name'),None),title=b.findtext('./Description/Title'),organism=b.findtext('./Description/Organism/OrganismName'),attributes=attrs))
    print('fetched',len(out),flush=True); time.sleep(.4)
json.dump(out,open(f'ena/metadata/{st}_biosamples.json','w'),indent=2)
print('done',len(out))
