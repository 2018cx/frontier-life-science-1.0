#!/usr/bin/env python3
import json,glob,re,collections,pathlib
rows={}
for p in glob.glob('/app/analysis/data/pubchem_assay_summaries/*.json'):
    x=json.load(open(p))
    for a in x['AssaySummaries']['AssaySummary']:
        rows[int(a['AID'])]=a
print('unique assays',len(rows))
keys=collections.Counter()
for a in rows.values(): keys.update(a.keys())
print('keys',keys)
pat=re.compile(r'CACNA1C|Cav?1\.2|calcium channel|L-type|patch.?clamp|electrophysiolog|calcium flux|calcium influx|voltage.?gated',re.I)
hits=[]
for aid,a in rows.items():
    text=' '.join(str(a.get(k,'')) for k in ['Name','SourceName','SourceID','Description','Protocol','Comment'])
    if pat.search(text): hits.append((aid,a,text))
print('relevant text hits',len(hits))
out=[]
for aid,a,text in hits:
    out.append({'AID':aid,'SourceName':a.get('SourceName'),'SourceID':a.get('SourceID'),'Name':a.get('Name'),'Description':a.get('Description'),'Protocol':a.get('Protocol'),'Comment':a.get('Comment')})
json.dump(out,open('/app/analysis/results/pubchem_relevant_assays.json','w'),indent=1)
for aid,a,text in sorted(hits):
    print('\nAID',aid,'SOURCE',a.get('SourceName'),'ID',a.get('SourceID'))
    print('NAME',a.get('Name'))
    print('DESC',str(a.get('Description'))[:1500].replace('\n',' '))
    print('PROTO',str(a.get('Protocol'))[:1000].replace('\n',' '))
