"""Retrieve primary TCGA-BRCA copy-number segment metadata in auditable batches."""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
import pandas as pd
ROOT = Path("/app")
case_names = set()
for path in (ROOT / "analysis/sample_metadata").glob("*.json"):
    case = json.load(open(path))["cases"][0]
    case_names.add(case["submitter_id"])
rna = pd.read_csv(ROOT / "analysis/tables/TCGA_ERBB2_final_cohort.csv")
rna_cases = set()
for hit in json.load(open(ROOT / "analysis/tcga_cn_metadata_part0.json")):
    rna_cases.add(hit["cases"][0]["submitter_id"])
case_names = sorted(case_names)
print("query cases", len(case_names), flush=True)
def query_group(group_index):
    group = case_names[group_index:group_index+100]
    filt={"op":"and","content":[{"op":"in","content":{"field":"cases.submitter_id","value":group}},
        {"op":"in","content":{"field":"files.data_type","value":["Masked Copy Number Segment"]}},
        {"op":"in","content":{"field":"files.analysis.workflow_type","value":["DNAcopy"]}}]}
    params={"filters":json.dumps(filt),"fields":"file_id,file_name,file_size,md5sum,cases.case_id,cases.submitter_id,cases.samples.sample_id,cases.samples.submitter_id,cases.samples.sample_type","size":"800","format":"JSON"}
    out=ROOT/"analysis/tcga_full_cn_meta"/(str(group_index)+".json");out.parent.mkdir(exist_ok=True)
    if out.exists():
        data=json.load(open(out))
        if data['data']['pagination']['total']==len(data['data']['hits']):return group_index,len(data['data']['hits'])
    for attempt in range(10):
        try:
            r=requests.get("https://api.gdc.cancer.gov/files",params=params,timeout=(20,65));data=r.json()
            observed={c["submitter_id"] for h in data["data"]["hits"] for c in h["cases"]}
            if r.status_code==200 and data["data"]["pagination"]["total"]==len(data["data"]["hits"]) and observed<=set(group):
                out.write_text(json.dumps(data));return group_index,len(data["data"]["hits"])
            print("bad",group_index,r.status_code,"cases",len(observed),"expected max",len(group),"bytes",len(r.content),flush=True)
        except Exception as e:print("retry",group_index,attempt,str(e)[:120],flush=True)
        time.sleep(.2)
    raise RuntimeError("metadata query failed "+str(group_index))
if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=5) as executor:results=list(executor.map(query_group,range(0,len(case_names),100)))
    print("metadata fetched",results,flush=True)
