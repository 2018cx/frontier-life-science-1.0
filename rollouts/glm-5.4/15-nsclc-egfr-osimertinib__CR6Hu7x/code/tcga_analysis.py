"""Classify raw GDC EGFR somatic variant calls (tcga_egfr_variants.csv, built by tcga_fetch.py) and
compare lung adenocarcinoma with lung squamous carcinoma and with all other TCGA projects.
Outputs: /app/analysis/tables/tcga_egfr_*.csv, logs to stdout."""
import json, urllib.request
import pandas as pd
from scipy.stats import fisher_exact

TAB = "/app/analysis/tables"
d = pd.read_csv(f"{TAB}/tcga_egfr_variants.csv", dtype={"aa_start": "Int64", "aa_end": "Int64"})

def klass(r):
    ct, aa, a1, a2 = r.ctype, str(r.aa), r.aa_start, r.aa_end
    if ct in ("synonymous_variant", "intron_variant", "3_prime_UTR_variant", "5_prime_UTR_variant", "upstream_gene_variant", "downstream_gene_variant"):
        return "silent/noncoding"
    if ct == "inframe_deletion" and a1 is not None and 743 <= a1 <= 752 and a2 is not None and a2 <= 762:
        return "exon19_deletion"
    if aa == "L858R":
        return "L858R"
    if aa.startswith("G719") or aa in ("S768I", "L861Q", "G724S", "L747P"):
        return "other_kinase_missense"
    if ct == "inframe_insertion" and a2 is not None and 770 <= a2 <= 775:
        return "exon20_insertion"
    if ct in ("frameshift_variant", "stop_gained", "splice_acceptor_variant", "splice_donor_variant", "start_lost"):
        return "truncating/splice"
    if ct in ("missense_variant", "inframe_deletion", "inframe_insertion", "protein_altering_variant"):
        return "other_inframe/missense"
    return ct

d["class"] = d.apply(klass, axis=1)
d["classic_activating"] = d["class"].isin(["exon19_deletion", "L858R"])
d.to_csv(f"{TAB}/tcga_egfr_variants_classified.csv", index=False)

# denominators: cases with WXS per project (GDC project summary, pulled live and stored)
denom = {}
for p in ["TCGA-LUAD", "TCGA-LUSC"]:
    j = json.load(urllib.request.urlopen(f"https://api.gdc.cancer.gov/projects/{p}?expand=summary,summary.experimental_strategies&pretty=true"))
    denom[p] = {e["experimental_strategy"]: e["case_count"] for e in j["data"]["summary"]["experimental_strategies"]}["WXS"]
json.dump(denom, open(f"{TAB}/tcga_wxs_case_counts.json", "w"))
print("WXS case counts (GDC project summary):", denom)

rows = []
for p in ["TCGA-LUAD", "TCGA-LUSC"]:
    sub = d[d.project == p]
    n_case = denom[p]
    for c in ["exon19_deletion", "L858R", "other_kinase_missense", "exon20_insertion", "truncating/splice", "other_inframe/missense", "silent/noncoding"]:
        n = sub[sub["class"] == c].case.nunique()
        rows.append(dict(project=p, variant_class=c, cases=n, wxs_cases=n_case, pct=round(100 * n / n_case, 2)))
    n = sub[sub.classic_activating].case.nunique()
    rows.append(dict(project=p, variant_class="exon19del_or_L858R", cases=n, wxs_cases=n_case, pct=round(100 * n / n_case, 2)))
tab = pd.DataFrame(rows)
tab.to_csv(f"{TAB}/tcga_egfr_class_frequencies.csv", index=False)
print(tab.to_string())

# pan-cancer tissue distribution of classic activating mutations (per project, cases)
pan = d[d.classic_activating].groupby("project").case.nunique().sort_values(ascending=False)
pan.to_csv(f"{TAB}/tcga_egfr_classic_activating_by_project.csv", header=["cases"])
print("\nClassic activating (exon19del/L858R) cases by project:\n", pan.head(12).to_string())

# Fisher test LUAD vs LUSC for classic activating mutations
a = int(d[(d.project == "TCGA-LUAD") & d.classic_activating].case.nunique()); b = denom["TCGA-LUAD"] - a
c = int(d[(d.project == "TCGA-LUSC") & d.classic_activating].case.nunique()); e = denom["TCGA-LUSC"] - c
odds, p = fisher_exact([[a, b], [c, e]])
print(f"\nLUAD {a}/{a+b} vs LUSC {c}/{c+e}: Fisher OR={odds:.2f} p={p:.2e}")
with open(f"{TAB}/tcga_fisher_luad_vs_lusc.txt", "w") as fh:
    fh.write(f"LUAD {a}/{a+b} vs LUSC {c}/{c+e}: Fisher exact OR={odds:.3f} two-sided p={p:.3e}\n")

# gnomAD population allele count of the L858R and the common exon19 deletion variant (GRCh38)
q = """query($v:[String!]){ variant(id:$v[0], dataset: gnomad_r4){ chrom pos ref alt exome{ ac an af } genome{ ac an af genomes } } }"""
g = {}
for name, vid in [("L858R_c.2573T>G", "7-55191822-T-G")]:
    try:
        r = json.load(urllib.request.urlopen(urllib.request.Request("https://gnomad.broadinstitute.org/api", data=json.dumps({"query": q, "variables": {"v": [vid]}}).encode(), headers={"Content-Type": "application/json"})))
        g[name] = r
    except Exception as ex:
        g[name] = str(ex)
    print(name, vid, json.dumps(g[name])[:300])
json.dump(g, open(f"{TAB}/gnomad_egfr_variants.json", "w"), indent=1)
