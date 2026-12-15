import json, requests
genes = ["ACLY","HMGCR","ALB","SLC27A5"]
out = {}
for g in genes:
    r38 = requests.get(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json", timeout=30).json()
    r37 = requests.get(f"https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json", timeout=30).json()
    out[g] = {"GRCh38": {k:r38[k] for k in ("id","seq_region_name","start","end","strand","display_name","description")},
              "GRCh37": {k:r37[k] for k in ("id","seq_region_name","start","end","strand")}}
    print(g, json.dumps(out[g]))
json.dump(out, open("data/gene_coords.json","w"), indent=1)
