#!/usr/bin/env python3
import json,subprocess,urllib.parse,pandas as pd
stats=json.load(open('/app/analysis/data/impc_Cacna1c_statistical_results.json'))
rows=[r for r in stats if r['procedureName'] in ['Electrocardiogram (ECG)','Heart Weight','Organ Weight'] and r['status']=='Successful']
out=[]
for r in rows:
 q={'mgiGeneAccessionId':r['mgiGeneAccessionId'],'alleleAccessionId':r['alleleAccessionId'],'zygosity':r['zygosity'],'parameterStableId':r['parameterStableId'],'pipelineStableId':r['pipelineStableId'],'procedureStableId':r['procedureStableId'],'phenotypingCentre':r['phenotypingCentre'],'metadataGroup':r['metadataGroup']}
 url='https://www.mousephenotype.org/data/api/v1/genes/dataset/find_by_multiple_parameter?'+urllib.parse.urlencode(q)
 p=f"/app/analysis/data/impc_Cacna1c_{r['procedureStableId']}_{r['parameterStableId']}.json"
 subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','120',url,'-o',p],check=True)
 x=json.load(open(p))
 if not x: continue
 d=x[0]; s=d.get('summaryStatistics') or {}
 out.append({'procedure':d['procedureName'],'parameter':d['parameterName'],'unit':(d.get('unit') or {}).get('x'),'zygosity':d['zygosity'],'significant':d['significant'],'reportedP':d['reportedPValue'],'reportedEffect':d['reportedEffectSize'],'method':(d.get('statisticalMethod') or {}).get('name'),**{k:s.get(k) for k in s}})
json.dump(out,open('/app/analysis/data/impc_Cacna1c_cardio_nearraw.json','w'),indent=1)
pd.DataFrame(out).to_csv('/app/analysis/results/impc_Cacna1c_cardio_nearraw.tsv',sep='\t',index=False)
print(pd.DataFrame(out).to_string(index=False))
