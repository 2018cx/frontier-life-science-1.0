#!/usr/bin/env python3
import sys,json
sys.path.insert(0,'analysis/scripts')
import net,requests
terms=sys.argv[1:]
for term in terms:
 params={'query.cond':'asthma','query.intr':term,'pageSize':100,'format':'json','countTotal':'true'}
 r=requests.get('https://clinicaltrials.gov/api/v2/studies',params=params,timeout=120);r.raise_for_status();d=r.json()
 print('\nTERM',term,'total',d.get('totalCount'),'returned',len(d.get('studies',[])))
 for s in d.get('studies',[]):
  p=s['protocolSection']; ident=p['identificationModule']; status=p.get('statusModule',{}); design=p.get('designModule',{})
  print(ident.get('nctId'),'|',ident.get('briefTitle'),'|',status.get('overallStatus'),'| results',s.get('hasResults'),'|',design.get('studyType'),'|',design.get('phases'))
