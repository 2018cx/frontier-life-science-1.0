#!/usr/bin/env python3
import gzip
import json
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "analysis" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

def info_values(text):
    out = {}
    for token in text.split(";"):
        key, _, value = token.partition("=")
        out[key] = value
    return out

gnomad = json.loads((RAW / "gnomad_v4_MYH7.json").read_text())
assert "errors" not in gnomad
alleles = pd.DataFrame(gnomad["data"]["gene"]["variants"])
alleles["allele_key"] = alleles.variant_id.str.split("-").str[1:].str.join(":")
alleles["total_ac"] = alleles.apply(lambda row: sum((row[k] or {}).get("ac", 0) for k in ["exome", "genome"]), axis=1)
alleles["total_an"] = alleles.apply(lambda row: sum((row[k] or {}).get("an", 0) for k in ["exome", "genome"]), axis=1)
alleles["total_af"] = alleles.total_ac / alleles.total_an.replace(0, np.nan)
alleles["passing"] = alleles.apply(lambda row: all(not (row[k] or {}).get("filters") for k in ["exome", "genome"]), axis=1)
alleles.to_csv(TABLES / "gnomad_MYH7_alleles.csv", index=False)
print("gnomAD alleles:", len(alleles), "missense:", (alleles.consequence == "missense_variant").sum())

gene = json.loads((RAW / "MYH7_ensembl.json").read_text())
records = []
with gzip.open(RAW / "clinvar.vcf.gz", "rt") as stream:
    for line in stream:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[0] != "14" or not gene["start"] <= int(fields[1]) <= gene["end"]:
            continue
        info = info_values(fields[7])
        if "MYH7:" not in info.get("GENEINFO", ""):
            continue
        records.append({"variant_id": fields[2], "chrom": fields[0], "pos": int(fields[1]), "ref": fields[3], "alt": fields[4], **info})
clinvar = pd.DataFrame(records)
print("MYH7 ClinVar records", len(clinvar), "columns", list(clinvar))
clinvar["significance"] = clinvar.CLNSIG.fillna("").str.replace("_", " ", regex=False)
clinvar["hcm"] = clinvar.CLNDN.fillna("").str.contains("Hypertrophic_cardiomyopathy", case=False, regex=False)
clinvar["pathogenic"] = clinvar.significance.str.contains("Pathogenic", case=False) & ~clinvar.significance.str.contains("Conflicting", case=False)
clinvar["pathogenic_strong"] = clinvar.CLNSIG.fillna("").isin(["Pathogenic", "Pathogenic/Likely_pathogenic", "Likely_pathogenic"])
clinvar.to_csv(TABLES / "clinvar_MYH7_records.csv", index=False)
print("condition strings for P/LP MYH7 alleles")
print(clinvar.loc[clinvar.pathogenic, ["CLNDN", "CLNSIG"]].value_counts().head(30).to_string())
print("HCM-labelled alleles by significance")
print(clinvar.loc[clinvar.hcm, "significance"].value_counts().to_string())

clinvar["allele_key"] = clinvar.pos.astype(str) + ":" + clinvar.ref + ":" + clinvar.alt
combined = clinvar.merge(alleles[["allele_key", "variant_id", "consequence", "hgvsp", "hgvsc", "total_ac", "total_an", "total_af", "passing"]], on="allele_key", how="left")
combined.to_csv(TABLES / "clinvar_MYH7_gnomad_join.csv", index=False)
print("HCM-labelled exact-match table")
print(combined[combined.hcm].groupby("CLNSIG").agg(alleles=("allele_key", "size"), gnomAD_seen=("total_ac", "count"), median_AF=("total_af", "median"), max_AF=("total_af", "max")).to_string())

lp = combined[combined.pathogenic_strong & combined.hcm]
benign = combined[combined.significance.str.contains("benign", case=False, na=False)]
for name, subset in [("HCM_P_LP", lp), ("benign_any", benign)]:
    seen = subset.total_af.notna()
    print(name, "n", len(subset), "seen", int(seen.sum()), "AC sum", subset.total_ac.sum(), "medianAF", subset.total_af.median(), "AF>=1e-4", int((subset.total_af >= 0.0001).sum()))
from scipy.stats import fisher_exact
mask_split=clinvar.CLNSIG.fillna("").isin(["Pathogenic", "Pathogenic/Likely_pathogenic", "Likely_pathogenic"])
mask_hcm=clinvar.hcm
ben_mask=clinvar.CLNSIG.fillna("").isin(["Benign", "Likely_benign", "Benign/Likely_benign"])
missense=clinvar.MC.fillna("").str.contains("missense_variant")
lof=clinvar.MC.fillna("").str.contains("frameshift_variant|nonsense|splice_donor_variant|splice_acceptor_variant")
for feature,defined in [("missense",missense),("whole_gene_LOF",lof)]:
 a=(defined&mask_split&mask_hcm).sum();b=(~defined&mask_split&mask_hcm).sum();c=(defined&ben_mask).sum();d=(~defined&ben_mask).sum()
 print(feature,"strong HCM P/LP",a,b,"benign",c,d,"Fisher OR,p",fisher_exact([[a,b],[c,d]]))
print("HCM P/LP frequency table")
print(lp[["variant_id_x", "hgvsp", "CLNSIG", "CLNREVSTAT", "total_ac", "total_an", "total_af"]].sort_values("total_af", ascending=False).to_string(index=False))

constraint_file = RAW / "gnomad_MYH7_constraint.json"
if constraint_file.exists() and constraint_file.read_text().startswith("{"):
    constraint = json.loads(constraint_file.read_text())["data"]["gene"]["gnomad_constraint"]
    print("constraint", constraint)
    pd.DataFrame([constraint]).to_csv(TABLES / "gnomad_MYH7_constraint.csv", index=False)

gtex = pd.read_csv(RAW / "GTEx_v8_gene_median_tpm.gct.gz", sep="\t", skiprows=2).set_index("Description")
selected_genes = ["MYH7", "MYH6", "MYL2", "TNNT2", "GAPDH"]
tissues = ["Heart - Left Ventricle", "Heart - Atrial Appendage", "Muscle - Skeletal", "Liver", "Whole Blood"]
print("GTEx median TPM")
print(gtex.loc[selected_genes, tissues].to_string())
gtex.loc[selected_genes, tissues].to_csv(TABLES / "gtex_median_tpm.csv")
myh7 = gtex.loc["MYH7"].drop(index="Name")
print("MYH7 top normal tissues")
print(myh7.sort_values(ascending=False).head(8).to_string())
print("MYH7 LV expression fraction across 54 tissues", myh7["Heart - Left Ventricle"] / myh7.sum())
