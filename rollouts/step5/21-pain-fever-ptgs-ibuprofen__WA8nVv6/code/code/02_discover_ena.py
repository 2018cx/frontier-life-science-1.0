import json, pathlib, requests
out=pathlib.Path('/app/analysis/data')
queries=[
 'study_title="ibuprofen" AND study_title="pain"',
 'study_title="cyclooxygenase"',
 'study_title="PTGS2"',
 'study_title="prostaglandin E2" AND study_title="fever"',
 'study_title="PGE2" AND study_title="fever"',
 'study_title="fever" AND study_title="hypothalamus"',
 'study_title="nociceptor" AND study_title="prostaglandin"',
 'study_title="neuropathic pain" AND study_title="ibuprofen"',
]
allrows=[]
for query in queries:
 r=requests.get('https://www.ebi.ac.uk/ena/portal/api/search',params={'result':'study','query':query,'format':'json','limit':1000},timeout=90)
 print('\nQUERY',query,'HTTP',r.status_code)
 if r.status_code==200:
  rows=r.json(); print('N',len(rows))
  for row in rows: print(row['study_accession'],row.get('description',''))
  (out/('ena_'+str(len(allrows))+'.json')).write_text(json.dumps({'query':query,'result':rows},indent=2))
  for row in rows: row['query']=query; allrows.append(row)
 else: print(r.text[:500])
(out/'ena_search_results.json').write_text(json.dumps(allrows,indent=2))
