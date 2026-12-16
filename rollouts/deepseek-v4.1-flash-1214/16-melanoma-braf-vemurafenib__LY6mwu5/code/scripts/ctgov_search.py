import sys,json,requests
sys.path.insert(0,'/app/analysis');import net;net.install()
r=requests.get('https://clinicaltrials.gov/api/v2/studies',params={'query.term':sys.argv[1],'pageSize':100,'fields':'NCTId,BriefTitle,OverallStatus,Phase,EnrollmentCount,ResultsFirstPostDate,InterventionName,Condition'},timeout=60);print(r.status_code,len(r.content));d=r.json()
for x in d.get('studies',[]):
 p=x['protocolSection'];id=p['identificationModule']['nctId'];title=p['identificationModule'].get('briefTitle');phase=p.get('designModule',{}).get('phases');enr=p.get('designModule',{}).get('enrollmentInfo',{}).get('count');res=x.get('hasResults')
 print(id,'results='+str(res),phase,enr,title,sep='\t')
