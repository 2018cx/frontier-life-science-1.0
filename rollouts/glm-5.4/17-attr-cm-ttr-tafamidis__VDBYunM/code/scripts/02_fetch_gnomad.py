"""Pull every gnomAD v4 (GRCh38) short variant in TTR via the public GraphQL API,
including per-population allele counts. Raw JSON is stored verbatim."""
import json
import urllib.request

q = """{ gene(gene_symbol:"TTR", reference_genome:GRCh38) {
  variants(dataset:gnomad_r4) {
    variant_id rsid consequence
    genome { ac an af ac_hom ac_hemi
      populations { id ac an } }
  }
} }"""
req = urllib.request.Request(
    "https://gnomad.broadinstitute.org/api",
    data=json.dumps({"query": q}).encode(),
    headers={"Content-Type": "application/json"})
res = json.loads(urllib.request.urlopen(req, timeout=300).read())
json.dump(res, open("/app/data/raw/gnomad/TTR_gnomad_r4_variants.json", "w"))
v = res["data"]["gene"]["variants"]
print("variants:", len(v))
