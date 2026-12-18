import gzip, csv, requests, re, json
from pathlib import Path
ROOT=Path("/app/data/raw")
ids=[int(x.text) for x in __import__("xml.etree.ElementTree",fromlist=["parse"]).parse(ROOT/"clinvar_gla_search.xml").findall(".//Id")]
ids=set(ids)
print("search IDs",len(ids),flush=True)
r=requests.get("https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",stream=True,timeout=(30,300));r.raise_for_status()
print("download",r.status_code,r.headers.get("Content-Length"),flush=True)
z=gzip.open(r.raw,mode="rt")
found=[]
for line in z:
 m=re.match(r"^(\d+)\t.*$",line)
 if m and int(m.group(1)) in ids: found.append(line)
print("small variant summary",len(found),flush=True)
with open("/app/data/raw/clinvar_searched_small_variants.tsv","w") as f:f.write("AlleleID\trest\n");f.writelines(found)
