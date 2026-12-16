#!/usr/bin/env python3
import json,re,csv
R=json.load(open('/app/data/raw/clinvar_pkLR_esummary.json'))['records']; core={69,70,73,354,357,358,396,397,431,432,433,436,437,440}
pat=re.compile(r'p\.([A-Z][a-z]{2})(\d+)([A-Za-z=*]+)')
rows=[]
for k,r in R.items():
 m=pat.search(r.get('title',''))
 if not m or int(m.group(2)) not in core: continue
 g=r.get('germline_classification',{})
 rows.append({'variation_id':k,'position':int(m.group(2)),'ref_aa':m.group(1),'alt_aa':m.group(3),'title':r.get('title'),'classification':g.get('description'),'review_status':g.get('review_status'),'traits':';'.join(t.get('trait_name','') for t in g.get('trait_set',[])),'molecular_consequence':';'.join(r.get('molecular_consequence_list',[]))})
rows.sort(key=lambda x:(x['position'],x['variation_id']))
with open('/app/analysis/tables/pocket_variant_overlap.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
