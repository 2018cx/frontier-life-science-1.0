"""Locate migraine GWAS studies that have public summary statistics (GWAS Catalog v2 REST, study metadata only).
Used only to find summary-statistic files; no curated association results are read."""
import json,subprocess,sys
A="https://www.ebi.ac.uk/gwas/rest/api/v2/studies?diseaseTrait=Migraine&size=500&page="
h="www.ebi.ac.uk"; ip=subprocess.check_output(["python3","/app/analysis/bin/resolve.py",h]).decode().strip()
rows=[]
for page in range(50):
    d=None
    for t in range(8):
        r=subprocess.run(["curl","-s","-m","60","--noproxy","*","--resolve",f"{h}:443:{ip}",A+str(page)],capture_output=True,text=True)
        try:
            d=json.loads(r.stdout); break
        except Exception: pass
    st=d["_embedded"]["studies"]; rows+=st
    if len(st)<500: break
json.dump(rows,open("/app/data/raw/gwascat_migraine_studies.json","w"),indent=0)
print(len(rows),"studies")
for s in rows:
    if s.get("full_summary_stats_available"):
        print(s["accession_id"],"|",s.get("disease_trait",{}).get("trait"),"|",s["initial_sample_size"][:110],"|",s.get("publication_info",{}).get("title","")[:60],"|",(s.get("_links",{}).get("summary_statistics") or {}).get("href",""))
