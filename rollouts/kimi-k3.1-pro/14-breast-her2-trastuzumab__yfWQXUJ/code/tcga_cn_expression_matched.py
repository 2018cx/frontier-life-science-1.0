"""Match TCGA BRCA primary-tumour RNA to sample-exact allele-array segments."""
from pathlib import Path
import gzip
import hashlib
import json
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

ROOT = Path("/app")
OUT = ROOT / "analysis/tables"
OUT.mkdir(exist_ok=True)

rna = pd.read_csv(OUT / "TCGA_ERBB2_final_cohort.csv")
rna = rna[rna.sample_type == "Primary Tumor"].copy()
lookups = {}
for path in (ROOT / "analysis/sample_metadata").glob("*.json"):
    hit = json.load(open(path))
    for case in hit["cases"]:
        for sample in case.get("samples", []):
            lookups[(hit["file_id"], sample["sample_id"])] = (case.get("case_id"), case.get("submitter_id"), sample.get("submitter_id"), sample.get("sample_type"))
rows = [lookups.get((row.file_id, row.sample_id), (None,) * 4) for row in rna.itertuples()]
rna["case_uuid"] = [x[0] for x in rows]
rna["case"] = [x[1] for x in rows]
rna["sample_barcode"] = [x[2] for x in rows]
assert rna.case_uuid.notna().all() and rna.case.notna().all() and rna.sample_barcode.notna().all()
assert rna.file_id.is_unique and rna.sample_id.is_unique

# Resolve each copy-number file's UUID-linked aliquot through the expanded GDC case metadata.
cn_meta = {}
for base in [0, 100, 200, 300]:
    for hit in json.load(open(ROOT / f"analysis/tcga_cn_metadata_part{base}.json")):
        if "file_id" in hit:
            cn_meta[hit["file_id"]] = hit
cn_rows = []
entity_paths = sorted((ROOT / "analysis/tcga_cn_associated_entities").glob("*.json"))
for path in entity_paths:
    entity = json.load(open(path))
    file_id = entity["file_id"]
    assert file_id in cn_meta and entity["file_size"] == cn_meta[file_id]["file_size"]
    assert len(entity["associated_entities"]) == 1
    association = entity["associated_entities"][0]
    metadata_path = ROOT / "analysis/aliquot_full_metadata" / (association["entity_id"] + ".json")
    metadata = json.load(open(metadata_path))
    assert metadata["case_id"] == association["case_id"] == cn_meta[file_id]["cases"][0]["case_id"]
    aliquots = {}
    for sample in metadata["samples"]:
        for portion in sample.get("portions", []):
            for analyte in portion.get("analytes", []):
                for aliquot in analyte.get("aliquots", []):
                    aliquots[aliquot["aliquot_id"]] = (sample, analyte.get("analyte_type"), aliquot["submitter_id"])
    assert association["entity_id"] in aliquots
    sample, analyte_type, barcode = aliquots[association["entity_id"]]
    local = pd.read_csv(ROOT / "data/tcga_cn" / (file_id + ".txt"), sep="\t")
    assert list(local.columns) == ["GDC_Aliquot", "Chromosome", "Start", "End", "Num_Probes", "Segment_Mean"]
    segment_aliquot_ok = list(local.GDC_Aliquot.unique()) == [association["entity_id"]]
    cn_rows.append({"file_id": file_id, "file_size": entity["file_size"], "case_uuid": association["case_id"],
                    "segment_aliquot_matches": segment_aliquot_ok,
                    "case": metadata["submitter_id"], "cn_aliquot": association["entity_id"], "cn_barcode": barcode,
                    "analyte_type": analyte_type, "sample_id": sample["sample_id"], "sample": sample["submitter_id"],
                    "sample_type": sample["sample_type"], "segments": local.to_dict("records")})

cn = pd.DataFrame([{k: v for k, v in row.items() if k != "segments"} for row in cn_rows])
cn.to_csv(OUT / "TCGA_CN_sample_resolution_audit.csv", index=False)
print("GDC_FILE_UUID_RESOLUTION", len(cn), "expected_sizes_ok", all(row["file_size"] == (ROOT / "data/tcga_cn" / (row["file_id"] + ".txt")).stat().st_size for row in cn_rows))
print("CN_SAMPLE_TYPES", cn.sample_type.value_counts().to_dict(), "duplicate_sample_files", cn.duplicated("sample_id").sum())
print("CN_SEGMENT_ALIQUOT_MISMATCHES_EXCLUDED", cn[~cn.segment_aliquot_matches][["file_id", "case", "sample", "sample_type"]].to_dict("records"))

# GENCODE gene coordinates, rather than the wrong-assembly coordinates, define exact interval overlap.
genes = {}
with gzip.open(ROOT / "data/gencode.v36.annotation.gtf.gz", "rt") as source:
    for line in source:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) > 8 and fields[2] == "gene":
            attrs = dict(item.strip().split(" ", 1) for item in fields[8].rstrip(";").split(";") if item.strip())
            name = attrs.get("gene_name", "").strip('"')
            if name in {"ERBB2", "GRB7", "MIEN1"}:
                genes[name] = {"chromosome": fields[0].removeprefix("chr"), "start": int(fields[3]), "end": int(fields[4])}
assert set(genes) == {"ERBB2", "GRB7", "MIEN1"}
print("GENCODE_36_GENE_COORDINATES", genes)

# Selection is transcriptome-driven and matches the same primary tumour, not its normal control.
exact = lookups
rna_key = rna.set_index(["case_uuid", "sample_id"])
print("RNA_JOIN_KEYS_UNIQUE", rna_key.index.is_unique)
rna_key = rna.set_index(["case_uuid", "sample_id"])
print("RNA_JOIN_KEYS_UNIQUE", rna_key.index.is_unique)

records = []
broad = []
for row in cn_rows:
    key = (row["case_uuid"], row["sample_id"])
    if row["sample_type"] != "Primary Tumor" or not row["segment_aliquot_matches"] or key not in rna_key.index:
        continue
    expression = rna_key.loc[key]
    segments = pd.DataFrame(row["segments"])
    assert not segments.duplicated(["Chromosome", "Start", "End"]).any()
    item = {"file_id": row["file_id"], "cn_aliquot": row["cn_aliquot"], "cn_barcode": row["cn_barcode"],
            "case_uuid": row["case_uuid"], "case": row["case"], "sample_id": row["sample_id"], "sample": row["sample"],
            "sample_type": row["sample_type"], "rna_file_id": expression.file_id, "ERBB2_tpm": expression.ERBB2_tpm,
            "ERBB2_count": expression.ERBB2_count, "log2TPM": expression.log2TPM}
    for gene, loc in genes.items():
        overlap = segments[(segments.Chromosome == loc["chromosome"]) & (segments.Start <= loc["end"]) & (segments.End >= loc["start"])].copy()
        # Coordinates are closed. Fractional edge-segment overlap does not pretend to sub-segment resolution.
        overlap["length"] = np.minimum(overlap.End, loc["end"]) - np.maximum(overlap.Start, loc["start"]) + 1
        assert overlap.length.gt(0).all()
        item[gene + "_segments"] = len(overlap)
        item[gene + "_log2ratio"] = np.average(overlap.Segment_Mean, weights=overlap.length)
        if len(overlap) == 1:
            r = overlap.iloc[0]
            item[gene + "_segment_start"], item[gene + "_segment_end"] = int(r.Start), int(r.End)
            item[gene + "_probes"] = int(r.Num_Probes)
        else:
            item[gene + "_segment_start"] = int(overlap.Start.min())
            item[gene + "_segment_end"] = int(overlap.End.max())
            item[gene + "_probes"] = int(overlap.Num_Probes.sum())
        item[gene + "_naive_cn"] = 2 * 2 ** item[gene + "_log2ratio"]
    chr17 = segments[segments.Chromosome == "17"]
    arms = {
        "p": chr17[chr17.End <= 26_500_000],
        "q": chr17[chr17.Start >= 26_500_001],
    }
    for arm, frame in arms.items():
        item["chr17" + arm + "_length_logratio"] = np.average(frame.Segment_Mean, weights=frame.End - frame.Start + 1) if len(frame) else np.nan
        item["chr17" + arm + "_segments"] = len(frame)
    item["segments_total"] = len(segments)
    records.append(item)

matched = pd.DataFrame(records)
print("MATCHED_CN_RNA", matched.shape, "cases", matched.case_uuid.nunique(), "duplicate_CN_per_RNA", int(matched.duplicated("rna_file_id").sum()))
print("MATCHED_DUPFILE_COUNTS", matched.groupby("rna_file_id").size().value_counts().to_dict())
# If multiple genotyping aliquots map to one tumour, do not count them as biological independent observations.
# Assert exactly one CN measurement per tumour; no pseudoreplication.
assert not matched.duplicated("rna_file_id").any()
selected = matched.copy()
print("DEDUP_SENSITIVITY_ERBB2_LOGRATIO_RANGE", matched.groupby("rna_file_id").ERBB2_log2ratio.agg(lambda x: x.max() - x.min()).describe().to_dict())
print("SELECTED_ONE_CN_PER_TUMOUR", selected.shape)
print("SELECTED_COVERAGE_GENE_SEGMENT_COUNTS", {g: selected[g + "_segments"].value_counts().to_dict() for g in genes})
assert selected.rna_file_id.is_unique and selected.sample_id.is_unique
selected.to_csv(OUT / "TCGA_matched_ERBB2_CN_RNA.csv", index=False)
matched.to_csv(OUT / "TCGA_CN_RNA_all_candidate_joins.csv", index=False)
for threshold in [0.0, 0.5, 1.0, 2.0]:
    high = selected.ERBB2_log2ratio >= threshold
    low = ~high
    print("GAIN_BIN", threshold, "n_high", int(high.sum()), "n_low", int(low.sum()),
          "RNA_median_high_low", [float(selected.loc[high, "log2TPM"].median()), float(selected.loc[low, "log2TPM"].median())],
          "MW", stats.mannwhitneyu(selected.loc[high, "log2TPM"], selected.loc[low, "log2TPM"]),
          "Welch", stats.ttest_ind(selected.loc[high, "log2TPM"], selected.loc[low, "log2TPM"], equal_var=False))
print("RNA_CN_RELATION", "spearman", stats.spearmanr(selected.ERBB2_log2ratio, selected.log2TPM),
      "pearson", stats.pearsonr(selected.ERBB2_log2ratio, selected.log2TPM),
      "AUC_CN_predicting_RNA_above_normal95TPM", roc_auc_score(selected.log2TPM >= np.log2(167.25578 + 1), selected.ERBB2_log2ratio))
selected["ERBB2_expr_high_normal95"] = selected.ERBB2_tpm >= 167.25578
ct = pd.crosstab(selected.ERBB2_log2ratio >= 1, selected.ERBB2_expr_high_normal95).reindex(index=[False, True], columns=[False, True], fill_value=0)
print("GAIN_VS_HIGH_EXPRESSION_TABLE", ct.to_dict(), "Fisher", stats.fisher_exact(ct))
print("HIGH_CN_LOW_EXPRESSION", selected[(selected.ERBB2_log2ratio >= 1) & (selected.ERBB2_tpm < 167.25578)][["case", "sample", "ERBB2_tpm", "ERBB2_log2ratio"]].to_string(index=False))
for gene in genes:
    print("LOCUS_SEGMENT_CN", gene, selected[gene + "_log2ratio"].describe().to_dict(),
          "overlapping_segments_not_one", int((selected[gene + "_segments"] != 1).sum()))
focal_high = selected[(selected.ERBB2_log2ratio >= 1) & (selected.chr17q_length_logratio < 0.5)]
print("DISAGGREGATION_17q", "ERBB2_gain>=1", int((selected.ERBB2_log2ratio >= 1).sum()),
      "17q_arm_NA", int(selected.chr17q_length_logratio.isna().sum()),
      "broad17q>=0.5", int((selected.chr17q_length_logratio >= 0.5).sum()),
      "ERBB2gain_without_broad17q_n", len(focal_high),
      "ERBB2gain_without_broad17q_RNA_median", focal_high.log2TPM.median())
arm_corrected = selected.ERBB2_log2ratio - selected.chr17q_length_logratio
arm_valid = arm_corrected.notna()
print("ARM_BALANCE_EXPLORATORY", "spearman_residual_RNA", stats.spearmanr(arm_corrected[arm_valid], selected.loc[arm_valid, "log2TPM"]),
      "n", int(arm_valid.sum()), "arm_versus_locus_spearman", stats.spearmanr(selected.loc[arm_valid, "chr17q_length_logratio"], selected.loc[arm_valid, "ERBB2_log2ratio"]))
qc = {"n_cn_file_resolved": len(cn), "n_primary_RNA": len(rna), "n_candidate_joins": len(matched),
      "n_selected_matched": len(selected), "genes": genes,
      "gencode_md5": hashlib.md5(open(ROOT / "data/gencode.v36.annotation.gtf.gz", "rb").read()).hexdigest(),
      "n_CN_duplicated_sample_id": int(cn.duplicated("sample_id").sum()),
      "all_candidate_files_available": int(len(list((ROOT / "data/tcga_cn").glob("*.txt"))))}
json.dump(qc, open(ROOT / "analysis/tcga_cn_expression_metrics.json", "w"), indent=2)
