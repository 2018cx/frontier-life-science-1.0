import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
filters={"op":"in","content":{"field":"project.project_id","value":["TCGA-SKCM"]}}
fields='case_id,submitter_id,primary_site,disease_type,stage_at_diagnosis,tumor_stage,samples.sample_id,samples.submitter_id,samples.sample_type,samples.tissue_type,demographic.gender,demographic.age_at_index'
r=requests.get('https://api.gdc.cancer.gov/cases',params={'filters':json.dumps(filters),'fields':fields,'format':'JSON','size':1000},timeout=120)
print(r.status_code,len(r.content)); open('/app/analysis/outputs/gdc_skcm_cases.json','wb').write(r.content)
x=r.json()['data']; print('hits',len(x), 'pagination',r.json()['data']['pagination'])
