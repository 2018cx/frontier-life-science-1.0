#!/usr/bin/env python3
import json, glob, re, sys
rows=[]
for p in sorted(glob.glob(sys.argv[1]+'/*.json')):
    for a in json.load(open(p))['AssaySummaries']['AssaySummary']:
        text=' '.join(json.dumps(a.get(k,'')) for k in ['Name','Description','Protocol','Comment','Target'])
        if re.search(r'ADRB[12]|beta.?[12][ -]?adrenergic|adrenergic receptor beta.?[12]|beta.?adrenergic receptor', text, re.I):
            source=str(a.get('SourceName','')).lower()
            if any(blocked in source for blocked in ['chembl','bindingdb','iuphar']):
                continue
            rows.append(a)
print('matches',len(rows))
for a in rows:
    print('\nAID',a.get('AID'),'SOURCE',a.get('SourceName'),a.get('SourceID'))
    print('NAME',a.get('Name'))
    for k in ['Target','Description','Protocol','Comment']:
        v=a.get(k)
        if v:
            x=json.dumps(v) if not isinstance(v,str) else v
            print(k.upper(),x[:1500].replace('\n',' '))
json.dump(rows,open(sys.argv[2],'w'),indent=1)
