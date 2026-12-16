import json, urllib.request, sys
API="https://api.gdc.cancer.gov"
def post(ep, payload):
    req=urllib.request.Request(API+ep, data=json.dumps(payload).encode(), headers={"Content-Type":"application/json"})
    return json.load(urllib.request.urlopen(req, timeout=300))
from collections import Counter
p={"filters":{"op":"and","content":[{"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-BRCA"}},
  {"op":"=","content":{"field":"data_type","value":"Gene Expression Quantification"}},
  {"op":"=","content":{"field":"analysis.workflow_type","value":"STAR - Counts"}},
  {"op":"=","content":{"field":"access","value":"open"}}]},
 "fields":"file_id,file_name,cases.samples.sample_type,cases.samples.submitter_id,cases.submitter_id,data_format,file_size",
 "format":"JSON","size":"2000"}
r=post("/files",p); hits=r["data"]["hits"]; print("expr files",len(hits))
json.dump(hits,open("expr_files.json","w"))
print(Counter(h["cases"][0]["samples"][0]["sample_type"] for h in hits))
print(sum(h["file_size"] for h in hits)/1e9,"GB")
# gene level CN
p["filters"]["content"]=[c for c in p["filters"]["content"] if c["content"]["field"]!="analysis.workflow_type"]
for c in p["filters"]["content"]:
    if c["content"]["field"]=="data_type": c["content"]["value"]="Gene Level Copy Number"
p["fields"]+=" ,cases.samples.portions.analyte_type"
r=post("/files",p); hits=r["data"]["hits"]; print("CN files",len(hits), Counter(h["cases"][0]["samples"][0]["sample_type"] for h in hits), sum(h["file_size"] for h in hits)/1e6,"MB")
json.dump(hits,open("cn_files.json","w"))
print(Counter((h["data_format"],tuple(h["file_name"].split(".")[-2:])) for h in hits).most_common(5))
