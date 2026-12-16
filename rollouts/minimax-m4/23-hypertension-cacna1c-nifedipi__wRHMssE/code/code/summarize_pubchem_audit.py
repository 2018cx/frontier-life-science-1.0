#!/usr/bin/env python3
import json,glob,re,collections
rows={}
for p in glob.glob('/app/analysis/data/pubchem_assay_summaries/*.json'):
 for a in json.load(open(p))['AssaySummaries']['AssaySummary']: rows[int(a['AID'])]=a
text={aid:' '.join(str(a.get(k,'')) for k in ['Name','SourceName','SourceID','Description','Protocol','Comment','Target']) for aid,a in rows.items()}
def hits(pat): return [aid for aid,t in text.items() if re.search(pat,t,re.I)]
for label,pat in [('CACNA1C',r'CACNA1C'),('Cav1.2',r'Cav?1\.2|CAV1\.2'),('human CACNA1C target accession',r'Q13936')]:
 h=hits(pat); c=collections.Counter(rows[i]['SourceName'] for i in h)
 print(label,'assays',len(h),'sources',dict(c))
 print(' non-ChEMBL',[(i,rows[i]['SourceName'],rows[i]['Name']) for i in h if rows[i]['SourceName']!='ChEMBL'])
print('total linked assays',len(rows))
# identity
x=json.load(open('/app/analysis/data/pubchem_4485_properties.json'))['PropertyTable']['Properties'][0]
print('PubChem identity',x)
