"""Count BRAF codon-600 mutations in GDC open-access masked somatic mutation MAFs.

The primary V600E call is made from genomic coordinates and alleles only
(GRCh38 chr7:140753336 A>T; BRAF is on the minus strand so this is c.1799T>A),
without using the HGVSp annotation column. HGVSp is read only to list other
codon-600 changes for comparison.
"""
import glob, gzip, os, sys, collections, csv
import pandas as pd

cohort = sys.argv[1]
d = f"/app/data/raw/gdc/{cohort}"
files = sorted(glob.glob(f"{d}/*.maf.gz"))

V600E_POS, REF, ALT = 140753336, "A", "T"  # GRCh38
rows = []
other600 = collections.Counter()
builds = collections.Counter()
nras61 = collections.Counter()
vaf = {}
for f in files:
    fid = os.path.basename(f).split(".")[0]
    pts = set()
    per = collections.defaultdict(set)
    header = None
    with gzip.open(f, "rt") as h:
        for line in h:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if line.startswith("Hugo_Symbol"):
                header = p
                continue
            if len(p) < 16:
                continue
            patient = p[15][:12]
            pts.add(patient)
            builds[p[header.index("NCBI_Build")]] += 1
            if p[0] == "NRAS" and ".Gln61" in p[header.index("HGVSp")]:
                per["NRAS_Q61"].add(patient)
                nras61[p[header.index("HGVSp")]] += 1
            if p[0] == "NF1" and p[8] in ("Nonsense_Mutation", "Frame_Shift_Del",
                                          "Frame_Shift_Ins", "Splice_Site"):
                per["NF1_trunc"].add(patient)
            if p[0] != "BRAF":
                continue
            chrom, start, end = p[4], int(p[5]), int(p[6])
            tref, t1, t2 = p[10], p[11], p[12]
            alt = t2 if t2 != "." else t1
            # V600 codon on chr7 (plus strand, minus-strand gene): CAC = Val.
            # GTG->GAG (V600E)  = A>T at 140753336
            # GTG->AAG (V600K)  = C>T at 140753337 AND A>T at 140753336 (same reads);
            #                    GDC MAFs list this MNV either as one row or as two SNP rows.
            if (start, end, tref, alt) == (140753336, 140753336, "A", "T"):
                per["_A_T_336"].add(patient)
            if (start, end, tref, alt) == (140753337, 140753337, "C", "T"):
                per["_C_T_337"].add(patient)
            if (start, end) == (140753336, 140753337) and tref == "AC" and alt == "TT":
                per["_C_T_337"].add(patient); per["_A_T_336"].add(patient)
            if (start, end) == (140753335, 140753336) and tref == "CA" and alt == "AT":
                per["V600D"].add(patient)
            if "_A_T_336" in per and patient in per["_A_T_336"]:
                vaf.setdefault(patient, []).append((_int(p[header.index("t_alt_count")]) if "_int" in dir() else int(p[header.index("t_alt_count")] or 0),
                                                    int(p[header.index("t_depth")] or 0)))
            k2 = {(140753336, 140753336, "A", "C"): "V600G"}.get((start, end, tref, alt))
            if k2:
                per[k2].add(patient)
            if (start, end) == (140753334, 140753336) and tref == "TCA":
                per["V600_K601delinsE"].add(patient)
    both = per.get("_A_T_336", set()) & per.get("_C_T_337", set())
    per["V600E"] = per.get("_A_T_336", set()) - both      # A>T at 336 without C>T at 337
    per["V600K"] = per.get("_C_T_337", set())             # C>T at 337 (with or without the split A>T row)
    for k in ("_A_T_336", "_C_T_337"):
        per.pop(k, None)
    for pt in pts:
        rows.append(dict(file_id=fid, patient=pt,
                         **{k: 1 for k in per if pt in per[k]}))

df = pd.DataFrame(rows).fillna(0)
for c in df.columns:
    if c not in ("file_id", "patient"):
        df[c] = df[c].astype(int)
df.to_csv(f"/app/analysis/tables/tcga_{cohort}_braf_per_file.csv", index=False)
# collapse to patient level (some patients have >1 aliquot)
pat = df.groupby("patient").max(numeric_only=True).drop(columns=[])
pat.to_csv(f"/app/analysis/tables/tcga_{cohort}_braf_per_patient.csv")
n = len(pat)
print(f"files={len(files)} patients={n} builds={dict(builds)}")
for c in sorted(pat.columns):
    print(f"{c:16s} {int(pat[c].sum()):5d} / {n} = {pat[c].sum()/n:.4f}")
print("NRAS Gln61 rows:", dict(nras61))
import json
json.dump(vaf, open(f"/app/analysis/tables/tcga_{cohort}_v600e_readcounts.json", "w"))
