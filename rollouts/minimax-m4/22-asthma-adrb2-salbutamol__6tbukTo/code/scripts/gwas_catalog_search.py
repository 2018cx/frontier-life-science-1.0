#!/usr/bin/env python3
import sys,json
sys.path.insert(0,'analysis/scripts')
import net,requests
for term in sys.argv[1:]:
 r=requests.get('https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByDiseaseTrait',params={'diseaseTrait':term,'size':100},timeout=120)
 print('\nTERM',term,r.status_code,len(r.content),r.text[:500] if r.status_code!=200 else '')
 if r.status_code==200:
  d=r.json(); print('count',d.get('page',{}).get('totalElements'))
  for s in d.get('_embedded',{}).get('studies',[]):
   print(s.get('accessionId'),'|',s.get('diseaseTrait',{}).get('trait'),'|',s.get('publicationInfo',{}).get('title'),'|',s.get('publicationInfo',{}).get('publicationDate'),'| fullPvalue',s.get('fullPvalueSet'))
