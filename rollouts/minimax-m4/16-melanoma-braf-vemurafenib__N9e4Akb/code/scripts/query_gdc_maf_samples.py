import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
filters={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-SKCM"]}},
 {"op":"in","content":{"field":"data_type","value":["Masked Somatic Mutation"]}},
]}
fields='file_id,file_name,cases.case_id,cases.submitter_id,cases.samples.sample_id,cases.samples.submitter_id,cases.samples.sample_type'
r=requests.get('https://api.gdc.cancer.gov/files',params={'filters':json.dumps(filters),'fields':fields,'format':'JSON','size':1000},timeout=180)
print(r.status_code,len(r.content)); open('/app/analysis/outputs/gdc_skcm_maf_samples.json','wb').write(r.content)
x=r.json()['data']['hits']; print(len(x),x[0])
