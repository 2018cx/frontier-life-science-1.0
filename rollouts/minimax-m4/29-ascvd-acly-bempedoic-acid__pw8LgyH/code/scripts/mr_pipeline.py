"""Two-sample Mendelian randomization: LDL-C (GLGC 2021 EUR, excluding UKB)
-> CAD (UK Biobank Mbatchou 2021 Firth-corrected; Nelson 2017).

Steps
 1. select instruments: p<5e-8, MAF>=1%, N>=100k, distance clumping 1 Mb
 2. extract outcome rows by rsID from each harmonised GWAS file
 3. harmonise alleles and run IVW / weighted median / MR-Egger
"""
import gzip
import json
import sys

import numpy as np
import pandas as pd

EXP_SIG = "/app/analysis/data/glgc_ldl_noukb_gwsig.tsv"
OUTCOMES = {
    "CAD_UKB_Mbatchou": "/app/analysis/data/cad_ukb_mbatchou_h.tsv.gz",
    "CAD_Nelson2017": "/app/analysis/data/cad_nelson2017_h.tsv.gz",
}

# ---------- 1. instruments ----------
exp = pd.read_csv(EXP_SIG, sep="\t")
exp["pvalue"] = exp["pvalue"].astype(float)
exp["POOLED_ALT_AF"] = pd.to_numeric(exp["POOLED_ALT_AF"], errors="coerce")
exp["EFFECT_SIZE"] = pd.to_numeric(exp["EFFECT_SIZE"], errors="coerce")
exp["SE"] = pd.to_numeric(exp["SE"], errors="coerce")
exp["N"] = pd.to_numeric(exp["N"], errors="coerce")
exp["POS_b37"] = exp["POS_b37"].astype(int)
exp = exp[(exp.pvalue < 5e-8) & (exp.POOLED_ALT_AF.between(0.01, 0.99)) & (exp.N >= 100000)]
exp = exp.sort_values("pvalue")
keep = []
seen = {}
for _, r in exp.iterrows():
    c = str(r["CHROM"])
    pos = r["POS_b37"]
    if c in seen and any(abs(pos - p) < 1_000_000 for p in seen[c]):
        continue
    seen.setdefault(c, []).append(pos)
    keep.append(r)
inst = pd.DataFrame(keep).reset_index(drop=True)
inst.to_csv("/app/analysis/data/ldl_instruments.tsv", sep="\t", index=False)
print("instruments:", len(inst), "chromosomes:", inst.CHROM.nunique(), flush=True)
print(inst.head(10)[["rsID", "CHROM", "POS_b37", "REF", "ALT", "POOLED_ALT_AF", "EFFECT_SIZE", "SE", "pvalue", "N"]].to_string(index=False))
rsids = set(inst.rsID.dropna())

# ---------- 2. outcome extraction ----------
for name, path in OUTCOMES.items():
    out = "/app/analysis/data/%s_instruments.tsv" % name
    n = kept = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh, open(out, "w") as fo:
        header = fh.readline()
        fo.write(header)
        cols = header.rstrip("\n").split("\t")
        irsid = cols.index("hm_rsid") if "hm_rsid" in cols else None
        for line in fh:
            n += 1
            f = line.split("\t", 3)
            if irsid is not None and irsid < len(f) and f[irsid] in rsids:
                fo.write(line)
                kept += 1
    print("%s: scanned %d rows, kept %d" % (name, n, kept), flush=True)
