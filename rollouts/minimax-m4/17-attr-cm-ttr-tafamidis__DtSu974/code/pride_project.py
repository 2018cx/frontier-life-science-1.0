import sys,requests,json
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
for acc in ['PXD027961']:
 r=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}',timeout=120);print(r.status_code);d=r.json();
 for k in ['title','projectDescription','sampleProcessingProtocol','dataProcessingProtocol','sampleAttributes','diseases','organismsPart','references']:print(k,d.get(k))
