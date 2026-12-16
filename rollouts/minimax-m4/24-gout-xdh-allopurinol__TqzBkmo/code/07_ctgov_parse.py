"""Parse ClinicalTrials.gov v2 results into tidy tables."""
import sys, json
sys.path.insert(0, '/app/analysis')
import net, requests, pandas as pd

def fetch(nct, path=None):
    r = requests.get(f'https://clinicaltrials.gov/api/v2/studies/{nct}', timeout=(10,120))
    j = r.json()
    if path:
        open(path, 'w').write(json.dumps(j))
    return j

def outcome_table(j):
    rows = []
    om = j.get('resultsSection', {}).get('outcomeMeasuresModule', {}).get('outcomeMeasures', [])
    for o in om:
        groups = {g['id']: g.get('title', '') for g in o.get('groups', [])}
        denoms = {}
        for d in o.get('denoms', []):
            for c in d.get('counts', []):
                denoms[c['groupId']] = c.get('value')
        for cl in o.get('classes', []):
            ctitle = cl.get('title', '')
            for cat in cl.get('categories', []):
                cattitle = cat.get('title', '')
                for m in cat.get('measurements', []):
                    rows.append(dict(outcome=o.get('title', '')[:120], type=o.get('type'),
                                     timeFrame=o.get('timeFrame', ''), unit=o.get('unitOfMeasure', ''),
                                     paramType=o.get('paramType', ''), class_title=ctitle, category=cattitle,
                                     group=groups.get(m['groupId'], m['groupId']), n=denoms.get(m['groupId']),
                                     value=m.get('value'), spread=m.get('spread'),
                                     lower=m.get('lowerLimit'), upper=m.get('upperLimit')))
        if not o.get('classes'):
            for m in o.get('measurements', []):
                rows.append(dict(outcome=o.get('title', '')[:120], type=o.get('type'),
                                 timeFrame=o.get('timeFrame', ''), unit=o.get('unitOfMeasure', ''),
                                 paramType=o.get('paramType', ''), class_title='', category='',
                                 group=groups.get(m['groupId'], m['groupId']), n=denoms.get(m['groupId']),
                                 value=m.get('value'), spread=m.get('spread'),
                                 lower=m.get('lowerLimit'), upper=m.get('upperLimit')))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    nct = sys.argv[1]
    j = fetch(nct, f'/app/data/raw/ctgov_{nct}.json')
    df = outcome_table(j)
    df.to_csv(f'/app/analysis/tables/ctgov_{nct}_outcomes.tsv', sep='\t', index=False)
    p = j['protocolSection']
    print('NCT:', nct, '|', p['identificationModule']['briefTitle'])
    print('DESIGN:', p.get('designModule', {}).get('designInfo', {}), p.get('designModule', {}).get('enrollmentInfo'))
    print('ARMS:', [(a.get('label'), a.get('type')) for a in p.get('armsInterventionsModule', {}).get('armGroups', [])])
    print('n outcome rows:', len(df))
    pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 60)
    print(df.to_string(index=False))
