#!/usr/bin/env python3
"""Map genomic variant ids (chrom-pos-ref-alt, GRCh37) to PKLR protein changes
with Ensembl VEP (REST), restricted to the canonical transcript."""
import json, os, time, requests
RAW = "/app/data/raw"
ids = set()
try:
    g = json.load(open(f"{RAW}/gnomad/variants_PKLR_r2_1_1.json"))
    for v in g["data"]["gene"]["variants"]:
        if v.get("variant_id"): ids.add(v["variant_id"])
except Exception as e:
    print("no gnomad variants yet", e)
out = {}
B = "https://rest.ensembl.org"
ids = sorted(ids)
for i in range(0, len(ids), 200):
    chunk = ids[i:i + 200]
    for attempt in range(6):
        try:
            r = requests.post(B + "/vep/human/region", json={"ids": [c.replace("-", ":").replace(":", ":", 1).replace(":", "/", 1) if False else ":".join(c.split("-")) for c in chunk]},
                              params={"canonical": 1, "protein": 1, "hgvs": 1}, headers={"Content-Type": "application/json", "Accept": "application/json"}, timeout=120)
            if r.status_code == 200:
                for v in r.json():
                    vid = v["id"].replace(":", "-")
                    ts = [t for t in v.get("transcript_consequences", []) if t.get("canonical") == 1 and "PKLR" in t.get("gene_symbol", "")]
                    out[vid] = [ {k: t.get(k) for k in ("transcript_id", "gene_symbol", "consequence_terms", "protein_position", "amino_acids", "hgvsp", "hgvsc")} for t in ts ]
                break
            time.sleep(3)
        except Exception as e:
            print("retry", e); time.sleep(3)
    print(i, len(out), flush=True)
json.dump(out, open(f"{RAW}/ensembl/vep_gnomad_PKLR.json", "w"))
