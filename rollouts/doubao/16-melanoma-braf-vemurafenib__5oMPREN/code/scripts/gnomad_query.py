import json, urllib.request
def gql(q):
    req=urllib.request.Request('https://gnomad.broadinstitute.org/api/',
        data=json.dumps({'query':q}).encode(), headers={'Content-Type':'application/json'})
    return json.load(urllib.request.urlopen(req,timeout=60))
v=gql('{ variant(variantId: "7-140753336-A-T", dataset: gnomad_r4){ variant_id genome{ ac an homozygote_count } } }')
c=gql('{ variant(variantId: "19-44908684-T-C", dataset: gnomad_r4){ variant_id genome{ ac an } } }')
g=gql('{ gene(gene_symbol:"BRAF", reference_genome:GRCh38){ symbol gnomad_constraint{ pLI lof_z mis_z oe_lof oe_mis } } }')
out={'v600e_gnomad_r4':v['data']['variant'],'control_APOE_rs429358':c['data']['variant'],
     'BRAF_constraint':g['data']['gene']['gnomad_constraint']}
json.dump(out, open('/app/analysis/results/gnomad_evidence.json','w'), indent=1)
print(json.dumps(out, indent=1))
