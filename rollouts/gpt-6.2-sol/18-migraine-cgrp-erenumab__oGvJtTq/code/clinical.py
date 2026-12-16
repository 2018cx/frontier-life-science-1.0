import json
from pathlib import Path
A = Path(__file__).resolve().parent

def outcome(study, prefix):
    record = json.loads((A / f'{study}.download').read_text())
    protocol = record['protocolSection']
    print(study, protocol['designModule']['designInfo'])
    if study == 'NCT02456740':
        print(protocol['eligibilityModule']['eligibilityCriteria'].split('Exclusion Criteria:')[0])
    return next(o for o in record['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if o['title'].startswith(prefix))

def measurements(out, category):
    cl = next(c for c in out['classes'] if c.get('title') == category)
    return {m['groupId']: float(m['value']) for c in cl['categories'] for m in c['measurements'] if m['value'] != 'NA'}

flow = outcome('NCT01723514', 'Ratio of Post-capsaicin')
print(flow['title'], flow['paramType'], flow['description'])
groups = {g['id']: g['title'] for g in flow['groups']}
baseline = measurements(flow, 'Baseline')
for day in ('Day 8','Day 197'):
    m = measurements(flow, day)
    for a in flow['analyses']:
        if not a['groupDescription'].startswith(day + ':'):
            continue
        placebo, drug = a['groupIds']
        print(day, groups[drug], 'baseline P/T', baseline[placebo], baseline[drug],
              'follow-up P/T', m[placebo], m[drug], 'percent lower', round(100*(1-m[drug]/m[placebo]), 2),
              'posted CI and P', a['ciLowerLimit'], a['ciUpperLimit'], a['pValue'])

migraine = outcome('NCT02456740', 'Change From Baseline in Mean Monthly Migraine Days')
means = measurements(migraine, None)
groups = {g['id']: g['title'] for g in migraine['groups']}
print(migraine['title'], migraine['unitOfMeasure'], 'N', migraine['denoms'][0]['counts'])
for a in migraine['analyses']:
    placebo, drug = a['groupIds']
    print(groups[drug], 'placebo/drug', means[placebo], means[drug],
          'difference from rounded means', round(means[drug]-means[placebo],2),
          'posted difference, CI and P', a['paramValue'], a['ciLowerLimit'], a['ciUpperLimit'], a['pValue'])
