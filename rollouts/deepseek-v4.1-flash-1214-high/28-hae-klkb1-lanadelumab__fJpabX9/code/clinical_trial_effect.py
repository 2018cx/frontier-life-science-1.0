import json
ct=json.load(open('/app/data/raw/NCT02586805.json'))
o=ct['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
names={g['id']:g['title'] for g in o['groups']}
vals={m['groupId']:(float(m['value']),float(m['lowerLimit']),float(m['upperLimit'])) for m in o['classes'][0]['categories'][0]['measurements']}
ns={c['groupId']:int(c['value']) for c in o['denoms'][0]['counts']}
ctrl=vals['OG000'][0]
print('Primary outcome:',o['title'])
for gid,title in names.items():
    v,lo,hi=vals[gid]
    n=ns[gid]
    print(f'{title}: rate={v:.3f} (95% CI {lo:.3f}-{hi:.3f}), n={n}, point reduction vs placebo={(1-v/ctrl)*100:.1f}%')
