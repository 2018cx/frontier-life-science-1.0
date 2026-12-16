"""GTEx v8 cis-eQTL (release tar): ACLY eGene status and significant variant-gene pairs per tissue."""
import tarfile, gzip, pandas as pd, json
tf = tarfile.open("/app/data/raw/GTEx_Analysis_v8_eQTL.tar")
pairs = []; egenes = []
for n in tf.getnames():
    if "signif_variant_gene_pairs" in n:
        tissue = n.split("/")[-1].split(".v8")[0]
        with gzip.open(tf.extractfile(n), "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                if "ENSG00000131473" in line: pairs.append([tissue] + line.rstrip("\n").split("\t"))
        phdr = ["tissue"] + hdr
    elif "egenes" in n:
        tissue = n.split("/")[-1].split(".v8")[0]
        with gzip.open(tf.extractfile(n), "rt") as fh:
            eh = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                if "ENSG00000131473" in line: egenes.append([tissue] + line.rstrip("\n").split("\t"))
        ehdr = ["tissue"] + eh
P = pd.DataFrame(pairs, columns=phdr); P.to_csv("/app/analysis/tables/GTEx_v8_ACLY_signif_pairs.csv", index=False)
E = pd.DataFrame(egenes, columns=ehdr); E.to_csv("/app/analysis/tables/GTEx_v8_ACLY_egenes.csv", index=False)
print("ACLY is an eGene (permutation/FDR) in", len(E), "tissues:", sorted(E.tissue))
if len(E): print(E[["tissue", "variant_id", "pval_nominal", "slope", "slope_se", "pval_beta", "qval", "pval_nominal_threshold", "afc"]].to_string())
print(P.groupby("tissue").agg(n_pairs=("variant_id", "size"), n_variants=("variant_id", "nunique"), min_p=("pval_nominal", "min")).to_string())
json.dump({"tissues_with_ACLY_eGene": sorted(E.tissue), "n_signif_pairs_by_tissue": P.groupby("tissue").size().to_dict()}, open("/app/analysis/tables/GTEx_v8_ACLY_eGene_summary.json", "w"), indent=1)
