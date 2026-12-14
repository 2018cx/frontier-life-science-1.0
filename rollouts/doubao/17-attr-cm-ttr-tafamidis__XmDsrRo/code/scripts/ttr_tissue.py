import re, csv, json
xml = open("/app/analysis/data/E-MTAB-5214-configuration.xml").read()
labels = dict(re.findall(r'<assay_group id="(g\d+)" label="([^"]+)"', xml))
with open("/app/analysis/data/E-MTAB-5214-tpms.tsv") as f:
    header = next(f).rstrip("\n").split("\t")
    groups = header[2:]
    for line in f:
        if line.startswith("ENSG00000118271\tTTR\t"):
            vals = line.rstrip("\n").split("\t")[2:]
            break
rows = []
for g, cell in zip(groups, vals):
    parts = [float(x) for x in cell.split(",")]
    rows.append((labels.get(g, g), parts[2], parts[0], parts[4]))
rows.sort(key=lambda x: -x[1])
with open("/app/analysis/results/ttr_gtex_tissue.tsv", "w") as f:
    f.write("tissue\tmedian_TPM\tmin\tmax\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
print(f"{'tissue':38s} median  min   max")
for r in rows: print(f"{r[0]:38s} {r[1]:7.1f} {r[2]:5.1f} {r[3]:6.1f}")
med = {r[0]: r[1] for r in rows}
out = {"n_tissues": len(rows),
       "liver_median_TPM": med.get("liver"),
       "heart_left_ventricle_median_TPM": med.get("heart left ventricle"),
       "atrium_median_TPM": med.get("atrium auricular region"),
       "blood_median_TPM": med.get("blood"),
       "liver_over_heartLV_ratio": med.get("liver") / max(med.get("heart left ventricle"), 1e-9)}
json.dump(out, open("/app/analysis/results/ttr_gtex_summary.json", "w"), indent=1)
print("\n", out)
