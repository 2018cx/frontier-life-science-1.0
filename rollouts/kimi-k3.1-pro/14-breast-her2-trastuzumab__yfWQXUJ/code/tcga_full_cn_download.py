"""Fetch full TCGA BRCA candidate CN tables plus exact aliquot/sample metadata."""
from pathlib import Path
import json,requests,time,hashlib
from concurrent.futures import ThreadPoolExecutor
ROOT=Path("/app")
hits=json.load(open(ROOT/"analysis/tcga_full_cn_dictionary.json"))
paths={"entity":ROOT/"analysis/tcga_full_cn_associated_entities","aliquot":ROOT/"analysis/tcga_full_cn_aliquot_metadata","cn":ROOT/"data/tcga_full_cn"}
for path in paths.values():path.mkdir(parents=True,exist_ok=True)
def resolve(hit):
 p=paths["entity"]/(hit["file_id"]+".json")
 try:
  cached_entity=json.load(open(p)) if p.exists() else None
 except Exception:
  cached_entity=None
  p.unlink(missing_ok=True)
 if cached_entity is None:
  filt={"op":"in","content":{"field":"file_id","value":[hit["file_id"]]}}
  params={"filters":json.dumps(filt),"expand":"associated_entities","fields":"file_id,file_size,md5sum,associated_entities.entity_id","size":"1"}
  for attempt in range(10):
   try:
    r=requests.get("https://api.gdc.cancer.gov/files",params=params,timeout=(15,45))
    if r.status_code==200 and len(r.json().get("data",{}).get("hits",[]))==1:
     data=r.json()["data"]["hits"][0];assert data["file_size"]==hit["file_size"] and data["md5sum"]==hit["md5sum"]
     p.write_text(json.dumps(data));break
   except Exception:pass
   time.sleep(.2)
  else:return hit["file_id"],"FAILED_ENTITY"
 entity=json.load(open(p));aliquot=entity["associated_entities"][0]["entity_id"];ap=paths["aliquot"]/(aliquot+".json")
 try:
  cached_aliquot=json.load(open(ap)) if ap.exists() else None
 except Exception:
  cached_aliquot=None
  ap.unlink(missing_ok=True)
 if cached_aliquot is None:
  filt={"op":"in","content":{"field":"samples.portions.analytes.aliquots.aliquot_id","value":[aliquot]}}
  params={"filters":json.dumps(filt),"fields":"case_id,submitter_id,samples.sample_id,samples.submitter_id,samples.sample_type","expand":"samples,samples.portions,samples.portions.analytes,samples.portions.analytes.aliquots","size":"1"}
  for attempt in range(10):
   try:
    r=requests.get("https://api.gdc.cancer.gov/cases",params=params,timeout=(15,45))
    if r.status_code==200 and len(r.json().get("data",{}).get("hits",[]))==1:
     data=r.json()["data"]["hits"][0];assert data["case_id"]==entity["associated_entities"][0]["case_id"];ap.write_text(json.dumps(data));break
   except Exception:pass
   time.sleep(.2)
  else:return hit["file_id"],"FAILED_METADATA"
 cp=paths["cn"]/(hit["file_id"]+".txt")
 if not(cp.exists() and hashlib.md5(cp.read_bytes()).hexdigest()==hit["md5sum"]):
  for attempt in range(10):
   try:
    r=requests.get("https://api.gdc.cancer.gov/data/"+hit["file_id"],timeout=(15,90))
    if r.status_code==200 and len(r.content)==hit["file_size"] and hashlib.md5(r.content).hexdigest()==hit["md5sum"]:
     cp.write_bytes(r.content);break
   except Exception:pass
   time.sleep(.2)
  else:return hit["file_id"],"FAILED_CN"
 return hit["file_id"],"SAVED"
if __name__=="__main__":
 with ThreadPoolExecutor(max_workers=12) as executor:
  result=list(executor.map(resolve,hits))
 counts={k:len(list(paths[k].glob("*.json" if k!="cn" else "*.txt"))) for k in paths}
 (ROOT/"analysis/tcga_full_cn_download_state.json").write_text(json.dumps(counts))
 print("saved retries complete",counts,"failure_n",sum(r[1].startswith("FAILED") for r in result),flush=True)
