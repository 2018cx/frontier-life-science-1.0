#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


OUT = Path("/app/analysis/ld")
OUT.mkdir(parents=True, exist_ok=True)
VCF_BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
panel = pd.read_csv("/app/data/1000G_phase3_samples.panel", sep="\t")
eur_samples = panel.loc[panel["super_pop"] == "EUR", "sample"].tolist()
SESSION = requests.Session()
SESSION.mount("https://", HTTPAdapter(max_retries=Retry(total=6, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])))

eqtl = pd.read_csv("/app/analysis/gtex/all_own_gene_eqtls.tsv", sep="\t")
top_eqtl = []
for tissue, group in eqtl.groupby("tissueSiteDetailId"):
    top_eqtl.extend(group.sort_values("pValue").head(25)["snpId"].tolist())
top_eqtl = sorted(set(top_eqtl))

targets_by_region = {
    "CALCA": ("11", 14_900_000, 15_100_000, ["rs1496162", "rs16924840", "rs3061019"]),
    "CALCRL": ("2", 187_900_000, 188_700_000, ["rs11893893", "rs1293975768", "rs147273675", "rs370696277"] + top_eqtl),
    "TRPM8": ("2", 234_600_000, 234_950_000, ["rs4663983", "rs10187654"]),
}

variant_cache = Path("/app/analysis/variants")
variant_cache.mkdir(exist_ok=True)
resolved = {}
for _, _, _, targets in targets_by_region.values():
    for variant_id in targets:
        if variant_id in resolved:
            continue
        cache = variant_cache / f"{variant_id}_GRCh37.json"
        if not cache.exists():
            response = SESSION.get(f"https://grch37.rest.ensembl.org/variation/human/{variant_id}", params={"content-type": "application/json", "phenotypes": "0"}, timeout=90)
            response.raise_for_status()
            cache.write_text(json.dumps(response.json(), indent=2))
        variant = json.loads(cache.read_text())
        mappings = [mapping for mapping in variant.get("mappings", []) if mapping.get("seq_region_name") in {"1", "2", "11", "22"}]
        if not mappings:
            resolved[variant_id] = None
            continue
        mapping = mappings[0]
        alleles = mapping["allele_string"].split("/")
        resolved[variant_id] = {
            "chrom": mapping["seq_region_name"],
            "pos": int(mapping["start"]),
            "alleles": tuple(sorted(alleles)),
            "allele_string": mapping["allele_string"],
        }

genotypes = {}
missing = []
for gene, (chrom, start, end, targets) in targets_by_region.items():
    vcf = pysam.VariantFile(VCF_BASE.format(chrom=chrom))
    if set(eur_samples) - set(vcf.header.samples):
        raise RuntimeError(f"Missing EUR samples in {chrom} VCF")
    vcf_samples = list(vcf.header.samples)
    sample_indices = [vcf_samples.index(sample) for sample in eur_samples]
    wanted = {variant_id for variant_id in targets if resolved.get(variant_id) and resolved[variant_id]["chrom"] == chrom}
    position_map = {}
    for variant_id in wanted:
        position_map.setdefault((resolved[variant_id]["pos"], resolved[variant_id]["alleles"]), []).append(variant_id)
    found = set()
    for record in vcf.fetch(chrom, start, end):
        matched = position_map.get((record.pos, tuple(sorted(record.alleles))), [])
        if not matched:
            continue
        dosage = np.full(len(eur_samples), np.nan)
        for output_index, sample_index in enumerate(sample_indices):
            genotype = record.samples[sample_index]["GT"]
            if genotype is None or any(allele is None for allele in genotype):
                continue
            if len(record.alleles) > 2 or any(allele not in (0, 1) for allele in genotype):
                continue
            dosage[output_index] = sum(genotype)
        for variant_id in matched:
            genotypes[variant_id] = dosage
            found.add(variant_id)
    for variant_id in set(targets) - found:
        missing.append({"variant_id": variant_id, "reason": "not_found_in_region"})
    print(gene, "targets", len(wanted), "found", len(found), flush=True)


def ld_pair(variant_a, variant_b):
    if variant_a not in genotypes or variant_b not in genotypes:
        return None
    dosage_a = genotypes[variant_a]
    dosage_b = genotypes[variant_b]
    mask = np.isfinite(dosage_a) & np.isfinite(dosage_b)
    if mask.sum() < 50:
        return None
    correlation = float(np.corrcoef(dosage_a[mask], dosage_b[mask])[0, 1])
    return {"n_samples": int(mask.sum()), "r": correlation, "r2": correlation**2}


pairs = [
    ("CALCA_migraine_leads", "rs1496162", "rs16924840"),
    ("CALCA_migraine_leads", "rs1496162", "rs3061019"),
    ("CALCRL_migraine_leads", "rs11893893", "rs1293975768"),
    ("CALCRL_migraine_leads", "rs11893893", "rs147273675"),
    ("CALCRL_migraine_leads", "rs11893893", "rs370696277"),
    ("TRPM8_positive_control", "rs4663983", "rs10187654"),
]
for variant in ["rs11893893", "rs1293975768", "rs147273675"]:
    for eqtl_variant in top_eqtl:
        pairs.append(("CALCRL_migraine_to_eqtl", variant, eqtl_variant))

rows = []
for category, variant_a, variant_b in pairs:
    result = ld_pair(variant_a, variant_b)
    row = {"category": category, "variant_a": variant_a, "variant_b": variant_b}
    row.update(result if result else {"n_samples": None, "r": None, "r2": None})
    rows.append(row)
result_frame = pd.DataFrame(rows)
result_frame.to_csv(OUT / "pairwise_ld.tsv", sep="\t", index=False)
pd.DataFrame(missing).to_csv(OUT / "missing_variants.tsv", sep="\t", index=False)

metadata = {
    "reference": "1000 Genomes phase 3 integrated V5b",
    "population": "EUR (503 unrelated samples as provided)",
    "vcf_template": VCF_BASE,
    "n_eur_samples": len(eur_samples),
    "top_eqtl_variants_per_tissue": 25,
    "n_eqtl_variants_tested": len(top_eqtl),
}
(OUT / "ld_metadata.json").write_text(json.dumps(metadata, indent=2))
print(result_frame.sort_values("r2", ascending=False).head(30).to_string(index=False), flush=True)
print("missing", missing, flush=True)
