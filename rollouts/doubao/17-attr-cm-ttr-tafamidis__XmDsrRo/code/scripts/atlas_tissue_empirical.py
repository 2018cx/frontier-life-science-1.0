import csv, json
with open("/app/analysis/data/E-MTAB-5214-tpms.tsv") as f:
    rdr = csv.reader(f, delimiter="\t")
    header = next(rdr)[2:]
    data = {row[1]: row[2:] for row in rdr if len(row) > 2}
def stats(gene, g):
    p = data[gene][header.index(g)].split(",")
    return tuple(float(x) for x in p)  # min,Q1,median,Q3,max
def top(gene, n=3):
    return sorted(((stats(gene,g)[2], g) for g in header), reverse=True)[:n]
# anchor columns by markers
liver = top("ALB",1)[0][1]
lung = top("SFTPB",1)[0][1]
thyroid = top("TG",1)[0][1]
pituitary = top("PRL",1)[0][1]
blood = top("HBB",1)[0][1]
# cardiac: MYL7 (atrial) vs MYH7 ventricles
myl7 = {g: stats("MYL7",g)[2] for g in header}
myh7 = {g: stats("MYH7",g)[2] for g in header}
atrium = max(myl7, key=myl7.get)
ventricle_candidates = sorted(((myh7[g], g) for g in header if g != atrium), reverse=True)[:2]
skmuscle = top("CKM",1)[0][1] if "CKM" in data else None
print("anchors:", {"liver":liver,"lung":lung,"thyroid":thyroid,"pituitary":pituitary,"blood":blood,
                   "atrium":atrium,"top_MYH7":ventricle_candidates,"skmuscle":skmuscle})
key_cols = {"liver": liver, "atrium (MYL7+)": atrium,
            "cardiac MYH7#1": ventricle_candidates[0][1], "cardiac MYH7#2": ventricle_candidates[1][1],
            "blood (HBB+)": blood, "skeletal muscle (CKM+)": skmuscle, "lung": lung}
out = {}
print(f"\n{'tissue(marker-inferred)':28s} {'TTR median TPM':>14s} {'Q1':>6s} {'Q3':>6s} {'max':>8s}")
for name, g in key_cols.items():
    if not g: continue
    mn,q1,med,q3,mx = stats("TTR", g)
    out[name] = {"column": g, "median_TPM": med, "Q1": q1, "Q3": q3, "max": mx}
    print(f"{name:28s} {med:14.2f} {q1:6.1f} {q3:6.1f} {mx:8.1f}")
# rank of TTR in liver vs all columns
ranks = sorted(((stats("TTR",g)[2], g) for g in header), reverse=True)
rank = [i for i,(v,g) in enumerate(ranks,1) if g == liver][0]
out["liver_TTR_rank_of_n"] = [rank, len(header)]
json.dump(out, open("/app/analysis/results/ttr_gtex_empirical.json","w"), indent=1)
print("\nliver TTR rank:", rank, "of", len(header), "tissues")
