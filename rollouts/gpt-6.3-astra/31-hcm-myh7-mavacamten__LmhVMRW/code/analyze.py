import json,collections
x=json.load(open('/app/analysis/clinvar_summaries.json')); d={}
for c in x:d.update({k:v for k,v in c['result'].items() if k!='uids'})
co=collections.Counter(); traits=collections.Counter()
for v in d.values():
 cl=v.get('germline_classification',{}).get('description',''); co[cl]+=1
 for t in v.get('germline_classification',{}).get('trait_set',[]): traits[t.get('trait_name','')]+=1
print('MYH7 records',len(d)); print('classifications',co); print('trait names top',traits.most_common(15))
# pathogenic+likely pathogenic counts, variant types
print('P/LP aggregate',sum(n for k,n in co.items() if k in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')))
