import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
filters={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-SKCM"]}},
 {"op":"in","content":{"field":"data_type","value":["Masked Somatic Mutation"]}},
]}
r=requests.get('https://api.gdc.cancer.gov/files',params={'filters':json.dumps(filters),'fields':'file_id,file_name,data_type,analysis.workflow_type,access,file_size,cases.case_id,cases.submitter_id','format':'JSON','size':1000},timeout=120)
print(r.status_code,len(r.content)); print(r.text[:2000])
open('/app/analysis/outputs/gdc_skcm_maf_files.json','wb').write(r.content)
