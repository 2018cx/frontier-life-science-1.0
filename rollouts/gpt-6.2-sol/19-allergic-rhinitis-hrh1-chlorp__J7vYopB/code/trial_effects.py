import json
from decimal import Decimal


def read(filename):
    source = json.load(open(filename))
    print(source['protocolSection']['identificationModule']['nctId'], source['protocolSection']['designModule'])
    return source['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']


def effects(o, treatment, placebo, select=lambda c: True):
    print(o['title'])
    print({g['id']: g['title'] for g in o['groups']})
    for cls in o.get('classes', []):
        if not select(cls): continue
        for c in cls['categories']:
            values = {m['groupId']: m.get('value') for m in c['measurements']}
            a, b = Decimal(values[treatment]), Decimal(values[placebo])
            print(cls.get('title'), c.get('title'), 'treated',a,'placebo',b,'treated minus placebo',a-b)
    for a in o.get('analyses', []):
        if set(a['groupIds']) == {treatment, placebo}:
            print('Registry model contrast', {k:a[k] for k in ['paramValue','ciPctValue','ciLowerLimit','ciUpperLimit','estimateComment','pValue'] if k in a})

trial = read('selected_trial.json')
for outcome in trial[:3]:
    effects(outcome, 'OG003', 'OG000')
trial = read('NCT02402465.json')
for i in [0,1,5]:
    effects(trial[i], 'OG002', 'OG001')
    if i in [0,5]: print('Registry omnibus tests:',[(a.get('pValue'),a.get('pValueComment')) for a in trial[i].get('analyses',[])])
trial = read('NCT01469234.json')
for outcome in trial[1:4]:
    effects(outcome,'OG001','OG002',lambda c:c['title'].startswith(('0 minutes','180 minutes')))
trial = read('NCT01586091.json')
for outcome in trial[:3]:
    ids = {g['title']:g['id'] for g in outcome['groups']}
    effects(outcome, ids['Fexofenadine'], ids['Placebo'])
