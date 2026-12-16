import json, urllib.request
from collections import Counter
API="https://api.gdc.cancer.gov"
def post(ep, payload):
    req=urllib.request.Request(API+ep, data=json.dumps(payload).encode(), headers={"Content-Type":"application/json"})
    return json.load(urllib.request.urlopen(req, timeout=600))
# discover HER2-related clinical field names
r=post("/files",{"filters":{"op":"and","content":[{"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-BRCA"}},{"op":"=","content":{"field":"data_category","value":"Clinical"}}]},"fields":"file_id,file_name,data_type,data_format","format":"JSON","size":"2000"})
json.dump(r["data"]["hits"],open("clinical_files.json","w")); print(Counter((h["data_type"],h["data_format"]) for h in r["data"]["hits"]))
# cases with expanded clinical
fields=["submitter_id","demographic.vital_status","demographic.days_to_death","demographic.days_to_birth","demographic.gender","diagnoses.days_to_last_follow_up","diagnoses.ajcc_pathologic_stage","diagnoses.primary_diagnosis","diagnoses.tumor_grade","diagnoses.estrogen_receptor_status","diagnoses.progesterone_receptor_status","diagnoses.lab_proc_her2_immunohistochemistry_receptor_status","diagnoses.her2_immunohistochemistry_level_result","diagnoses.ajcc_pathologic_t","diagnoses.ajcc_pathologic_n","diagnoses.days_to_diagnosis","diagnoses.treatments.treatment_type","diagnoses.treatments.treatment_or_therapy","diagnoses.treatments.pharmaceutical_therapy_type","exposures.breast_carcinoma_estrogen_receptor_status","exposures.breast_carcinoma_progesterone_receptor_status","exposures.breast_carcinoma_human_epidermal_growth_factor_receptor_2_status","samples.sample_type","samples.submitter_id","samples.sample_id","samples.portions.analyte_type"]
p={"filters":{"op":"=","content":{"field":"project.project_id","value":"TCGA-BRCA"}},"fields":",".join(fields),"format":"JSON","size":"2000"}
c=post("/cases",p)["data"]["hits"]; print("cases",len(c)); json.dump(c,open("clinical_cases.json","w"))
print("lab_proc_her2_ihc:",Counter(str(d.get("lab_proc_her2_immunohistochemistry_receptor_status")) for x in c for d in x.get("diagnoses",[])))
print("her2_level:",Counter(str(d.get("her2_immunohistochemistry_level_result")) for x in c for d in x.get("diagnoses",[])))
print("exposure her2:",Counter(str(e.get("breast_carcinoma_human_epidermal_growth_factor_receptor_2_status")) for x in c for e in x.get("exposures",[])))
print("ER:",Counter(str(d.get("estrogen_receptor_status")) for x in c for d in x.get("diagnoses",[])))
# gene-level CN restricted to tumour/normal solid tissue
p={"filters":{"op":"and","content":[{"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-BRCA"}},{"op":"=","content":{"field":"data_type","value":"Gene Level Copy Number"}},{"op":"=","content":{"field":"access","value":"open"}},{"op":"in","content":{"field":"cases.samples.sample_type","value":["Primary Tumor","Solid Tissue Normal"]}}]},"fields":"file_id,file_name,cases.samples.sample_type,cases.samples.submitter_id,cases.submitter_id,data_format","format":"JSON","size":"2000"}
h=post("/files",p)["data"]["hits"]; print("CN files",len(h),Counter(x["cases"][0]["samples"][0]["sample_type"] for x in h))
json.dump(h,open("cn_files.json","w"))
json.dump({"ids":[x["file_id"] for x in h]},open("cn_batch.json","w"))
