"""Pull raw EGFR somatic variant calls (GDC open access, GRCh38) with case linkage for all TCGA projects.
Output: /app/analysis/tables/tcga_egfr_variants.csv"""
import json,urllib.request,csv
def post(ep,body):
    req=urllib.request.Request("https://api.gdc.cancer.gov/"+ep,data=json.dumps(body).encode(),headers={"Content-Type":"application/json"})
    return json.load(urllib.request.urlopen(req))
# all unique EGFR ssms
ss=post("ssms",{"size":"10000","filters":{"op":"=","content":{"field":"genes.symbol","value":"EGFR"}},"format":"JSON"})
ids=[h["ssm_id"] for h in ss["data"]["hits"]]; print("unique EGFR ssms:",len(ids))
rows=[]
for i in range(0,len(ids),500):
    f={"op":"in","content":{"field":"ssm.ssm_id","value":ids[i:i+500]}}
    for frm in (0,1000):
        d=post("ssm_occurrences",{"size":1000,"from":frm,"filters":f,"expand":"case,case.project,ssm.consequence,ssm.consequence.transcript",
            "fields":"case.submitter_id,case.project.project_id,ssm.ssm_id,ssm.genomic_dna_change,ssm.start_position,ssm.reference_allele,ssm.tumor_allele,ssm.mutation_subtype,ssm.consequence.transcript.aa_change,ssm.consequence.transcript.is_canonical,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.aa_start,ssm.consequence.transcript.aa_end","format":"JSON"})
        if not d["data"]["hits"]: break
        for h in d["data"]["hits"]:
            s=h["ssm"]; can=[c["transcript"] for c in s.get("consequence",[]) if c["transcript"].get("is_canonical")]
            t=can[0] if can else (s.get("consequence",[{}])[0].get("transcript",{}) if s.get("consequence") else {})
            rows.append(dict(case=h["case"]["submitter_id"],project=h["case"]["project"]["project_id"],ssm_id=s["ssm_id"],dna=s["genomic_dna_change"],subtype=s["mutation_subtype"],
                 aa=t.get("aa_change",""),ctype=t.get("consequence_type",""),aa_start=t.get("aa_start",""),aa_end=t.get("aa_end","")))
# dedupe (same ssm in a case via multiple aliquots -> same ssm_occurrence id unique, so just dedupe rows)
seen=set(); out=[]
for r in rows:
    k=(r["case"],r["ssm_id"])
    if k not in seen: seen.add(k); out.append(r)
with open("/app/analysis/tables/tcga_egfr_variants.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print("occurrences:",len(out))
