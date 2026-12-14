#!/usr/bin/env python3
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


OUT = Path("/app/analysis/ld")
OUT.mkdir(parents=True, exist_ok=True)
SESSION = requests.Session()
SESSION.mount("https://", HTTPAdapter(max_retries=Retry(total=8, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])))
BASE = "https://gtexportal.org/api/v2/dataset/variant"
eqtl = pd.read_csv("/app/analysis/gtex/all_own_gene_eqtls.tsv", sep="\t")
eqtl = eqtl.loc[eqtl["geneSymbol"] == "CALCRL"].drop_duplicates("variantId")


def resolve_variant(variant_id):
    response = SESSION.get(BASE, params={"variantId": variant_id, "datasetId": "gtex_v8", "page": 0, "size": 10}, timeout=90)
    response.raise_for_status()
    data = response.json()["data"]
    if len(data) != 1:
        return {"variant_id": variant_id, "error": "not_resolved"}
    return {"variant_id": variant_id, **data[0]}


resolved = []
with ThreadPoolExecutor(max_workers=12) as pool:
    futures = [pool.submit(resolve_variant, variant_id) for variant_id in eqtl["variantId"]]
    for future in as_completed(futures):
        resolved.append(future.result())
pd.DataFrame(resolved).to_json(OUT / "all_calcrl_eqtl_variant_resolution.json", orient="records", indent=2)

variant_lookup = {}
for item in resolved:
    b37 = item.get("b37VariantId")
    if not b37:
        continue
    parts = b37.split("_")
    if len(parts) != 5:
        continue
    chrom, pos, ref, alt, build = parts
    variant_lookup.setdefault((chrom, int(pos), tuple(sorted([ref, alt]))), []).append(item["variant_id"])

panel = pd.read_csv("/app/data/1000G_phase3_samples.panel", sep="\t")
eur_samples = panel.loc[panel["super_pop"] == "EUR", "sample"].tolist()
vcf = pysam.VariantFile("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
samples = list(vcf.header.samples)
sample_indices = [samples.index(sample) for sample in eur_samples]
dosages = {}
for record in vcf.fetch("2", 187_900_000, 188_700_000):
    matched = variant_lookup.get(("2", record.pos, tuple(sorted(record.alleles))), [])
    if not matched or len(record.alleles) != 2:
        continue
    dosage = np.full(len(eur_samples), np.nan)
    for output_index, sample_index in enumerate(sample_indices):
        genotype = record.samples[sample_index]["GT"]
        if genotype is None or any(allele is None or allele not in (0, 1) for allele in genotype):
            continue
        dosage[output_index] = sum(genotype)
    for variant_id in matched:
        dosages[variant_id] = dosage

migraine_lead = json.loads(Path("/app/analysis/variants/rs11893893_GRCh37.json").read_text())
mapping = next(item for item in migraine_lead["mappings"] if item["seq_region_name"] == "2")
lead_key = ("2", int(mapping["start"]), tuple(sorted(mapping["allele_string"].split("/"))))
lead_record = next(record for record in vcf.fetch("2", int(mapping["start"]) - 1, int(mapping["start"])) if record.pos == int(mapping["start"]) and tuple(sorted(record.alleles)) == lead_key[2])
lead_dosage = np.full(len(eur_samples), np.nan)
for output_index, sample_index in enumerate(sample_indices):
    genotype = lead_record.samples[sample_index]["GT"]
    if genotype is not None and all(allele is not None and allele in (0, 1) for allele in genotype):
        lead_dosage[output_index] = sum(genotype)

rows = []
for variant_id, dosage in dosages.items():
    mask = np.isfinite(lead_dosage) & np.isfinite(dosage)
    correlation = float(np.corrcoef(lead_dosage[mask], dosage[mask])[0, 1]) if mask.sum() >= 50 else np.nan
    rows.append({"migraine_lead": "rs11893893", "eqtl_variant_id": variant_id, "n_samples": int(mask.sum()), "r": correlation, "r2": correlation**2})
result = pd.DataFrame(rows).sort_values("r2", ascending=False)
result.to_csv(OUT / "all_calcrl_eqtl_ld_with_rs11893893.tsv", sep="\t", index=False)
summary = {
    "n_unique_calcrl_eqtl_variants": int(eqtl["variantId"].nunique()),
    "n_resolved_to_b37": sum(bool(item.get("b37VariantId")) for item in resolved),
    "n_tested_with_1000g_genotypes": len(result),
    "max_r2": float(result["r2"].max()),
    "max_r2_variant": result.iloc[0]["eqtl_variant_id"],
    "n_eqtl_variants_r2_gt_0_2": int((result["r2"] > 0.2).sum()),
    "n_eqtl_variants_r2_gt_0_8": int((result["r2"] > 0.8).sum()),
}
(OUT / "all_calcrl_eqtl_ld_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2), flush=True)
print(result.head(20).to_string(index=False), flush=True)
