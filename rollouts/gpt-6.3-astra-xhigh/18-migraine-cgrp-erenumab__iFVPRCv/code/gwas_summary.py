import json

import pandas as pd

genes = {
    g["display_name"]: (str(g["seq_region_name"]), g["start"], g["end"])
    for g in json.load(open("analysis/genes.json"))
}
targets = ["CALCA", "CALCRL", "RAMP1"]

for kind in ["multi", "MA", "MO"]:
    print("\n###", kind)
    for gene in targets:
        chrom, start, end = genes[gene]
        data = pd.read_csv(f"analysis/{kind}_{gene}.tsv.gz", sep="\t")
        if kind == "multi":
            data = data[
                (data["#CHR"].astype(str) == chrom)
                & data.POS.between(start - 250_000, end + 250_000)
                & (data.all_meta_N >= 3)
            ].copy()
            in_gene = data[data.POS.between(start, end)]
            for label, subset in [("gene", in_gene), ("cis250kb", data)]:
                row = subset.loc[subset.all_inv_var_meta_p.idxmin()]
                print(
                    gene,
                    label,
                    "n=",
                    len(subset),
                    "variant=",
                    row.SNP,
                    "rsid=",
                    row.rsid,
                    "p=",
                    row.all_inv_var_meta_p,
                    "beta=",
                    row.all_inv_var_meta_beta,
                    "se=",
                    row.all_inv_var_meta_sebeta,
                    "k=",
                    row.all_meta_N,
                    "p_FG=",
                    row.fg_pval,
                    "p_MVP_EUR=",
                    row.MVP_EUR_pval,
                    "p_MVP_AFR=",
                    row.MVP_AFR_pval,
                    "p_MVP_HIS=",
                    row.MVP_HIS_pval,
                    "p_UKBB=",
                    row.ukbb_pval,
                    "pHet=",
                    row.all_inv_var_het_p,
                    "p_drop_FG=",
                    row.leave_fg_inv_var_meta_p,
                    "p_drop_UKBB=",
                    row.leave_ukbb_inv_var_meta_p,
                    "Bonferroni_within_subset=",
                    min(1, float(row.all_inv_var_meta_p) * len(subset)),
                )
        else:
            data = data[
                (data["#chrom"].astype(str) == chrom)
                & data.pos.between(start - 250_000, end + 250_000)
            ].copy()
            in_gene = data[data.pos.between(start, end)]
            for label, subset in [("gene", in_gene), ("cis250kb", data)]:
                row = subset.loc[subset.pval.idxmin()]
                print(
                    gene,
                    label,
                    "n=",
                    len(subset),
                    "variant=",
                    row.pos,
                    "rsid=",
                    row.rsids,
                    "nearest=",
                    row.nearest_genes,
                    "p=",
                    row.pval,
                    "beta=",
                    row.beta,
                    "se=",
                    row.sebeta,
                    "AF=",
                    row.af_alt,
                    "case_AF=",
                    row.af_alt_cases,
                    "control_AF=",
                    row.af_alt_controls,
                    "Bonferroni_within_subset=",
                    min(1, float(row.pval) * len(subset)),
                )
