#!/usr/bin/env python3
import json
import math
from pathlib import Path

import pandas as pd


report = Path("/app/proof/report.md").read_text()
assert len(report.encode()) >= 200

ukb = pd.read_csv("/app/analysis/ukb_gera/region_summary.tsv", sep="\t").set_index("gene_window")
fg = pd.read_csv("/app/analysis/finn_gen/region_summary.tsv", sep="\t")
meta = pd.read_csv("/app/analysis/integrated_genetics/exact_variant_replication_and_meta.tsv", sep="\t")
ld = json.loads(Path("/app/analysis/ld/all_calcrl_eqtl_ld_summary.json").read_text())
structure = json.loads(Path("/app/analysis/structures/structure_analysis_summary.json").read_text())

assert ukb.loc["CALCA", "variant_id"] == "rs1496162"
assert abs(ukb.loc["CALCA", "p_value"] - 7.683e-10) < 1e-15
assert abs(ukb.loc["CALCRL", "p_value"] - 0.006383) < 1e-9
assert int(ukb.loc["CALCA", "n_p_lt_5e8"]) == 20
assert int(ukb.loc["TRPM8", "n_p_lt_5e8"]) == 64

calca_meta = meta.loc[(meta["gene_window"] == "CALCA") & (meta["finn_gen_phenotype"] == "MIGRAINE_TRIPTAN")].iloc[0]
assert math.isclose(calca_meta["p_meta"], 1.367616e-14, rel_tol=1e-6)
trpm8_meta = meta.loc[(meta["gene_window"] == "TRPM8") & (meta["finn_gen_phenotype"] == "MIGRAINE_TRIPTAN")].iloc[0]
assert math.isclose(trpm8_meta["p_meta"], 3.298677e-28, rel_tol=1e-6)
assert abs(ld["max_r2"] - 0.012830102745619782) < 1e-12
assert ld["n_eqtl_variants_r2_gt_0_2"] == 0

for copy in structure["copies"]:
    assert copy["interface_atom_pairs_lt_4A"] in {224, 244}
    assert 1200 < copy["buried_surface_area_antibody_receptor_A2"] < 1400
for overlap in structure["antibody_cgrp_steric_overlap"]:
    assert overlap["antibody_cgrp_min_atom_distance_angstrom"] < 0.3
    assert overlap["antibody_atoms_with_cgrp_atom_lt_4A"] >= 128
    assert overlap["n_shared_receptor_contact_residues"] == 0

for token in ["7.683×10⁻¹⁰", "6.041×10⁻¹³", "1.368×10⁻¹⁴", "0.0128", "1,346.14 Å²", "0.285 Å", "128", "partially established"]:
    assert token in report, token

for path in [
    "/app/data/download_manifest.json",
    "/app/analysis/ukb_gera/genomewide_qc.json",
    "/app/analysis/finn_gen/region_summary.tsv",
    "/app/analysis/gtex/median_expression.tsv",
    "/app/analysis/ld/all_calcrl_eqtl_ld_summary.json",
    "/app/analysis/structures/structure_analysis_summary.json",
    "/app/analysis/figures/gwas_locus_scans.png",
    "/app/analysis/figures/structure_metrics.png",
]:
    assert Path(path).exists() and Path(path).stat().st_size > 0, path

print("report validation passed")
