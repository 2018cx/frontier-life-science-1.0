import requests,json
q='{ gene(gene_symbol:"%s", reference_genome:GRCh38){ gene_id symbol gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper } } }'
out={}
for g in ['ADRB2','ADRB1','CHRM3']:
 r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':q%g},timeout=30); r.raise_for_status(); out[g]=r.json()['data']['gene']
json.dump(out,open('/app/analysis/output/gnomad_constraint.json','w'),indent=2)
print(json.dumps(out,indent=2))
