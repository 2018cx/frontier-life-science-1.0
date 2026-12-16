import requests,concurrent.futures,re
from pathlib import Path
ids='NCT01994889 NCT00694161 NCT00925002 NCT00674843 NCT03997383 NCT04153149 NCT01513681 NCT01435655 NCT02791230'.split()
def run(n):
 p={'fields':'NCTId,BriefTitle,ArmGroup,ParticipantFlowModule,OutcomeMeasuresModule,DesignInfo'}
 try:
  r=requests.get(f'https://clinicaltrials.gov/api/v2/studies/{n}',params=p,timeout=22);print(n,r.status_code,len(r.content));r.raise_for_status();d=r.json(); (Path('/app/data/raw')/f'{n}.json').write_text(r.text)
  m=d.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]);print(n,d.get('protocolSection',{}).get('identificationModule',{}).get('briefTitle'),[(i,x.get('title')) for i,x in enumerate(m)])
 except Exception as e:print(n,e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(run,ids))
