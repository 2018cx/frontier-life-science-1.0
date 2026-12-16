import sys, json, os; sys.path.insert(0,"/app/analysis")
from tabix_remote import TabixRemote

BASE = "https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_%s.gz"
TRAITS = {"K11_REFLUX":"Gastro-oesophageal reflux disease",
          "K11_GULC":"Gastric ulcer",
          "K11_DULC":"Duodenal ulcer",
          "K11_PULC":"Peptic ulcer",
          "K11_GASTRODUOULC":"Gastroduodenal ulcer",
          "K11_CHRONGASTR":"Chronic gastritis"}
# GRCh38 gene coordinates from Ensembl REST (this session)
GENES = {"ATP4A": ("19", 35549339, 35563658),
         "ATP4B": ("13", 113648804, 113658198)}
FLANK = 500_000
COLS = ["chrom","pos","ref","alt","rsid","nearest_gene","pval","mlogp","beta","se","af_alt","af_cases","af_controls"]

summary = {}
for trait, tname in TRAITS.items():
    url = BASE % trait
    t = TabixRemote(url)
    for g,(c,s,e) in GENES.items():
        w0, w1 = s-FLANK, e+FLANK
        rows = t.fetch(c, w0, w1)
        out = f"fg/{trait}_{g}_win.tsv"
        with open(out,"w") as f:
            f.write("\t".join(COLS)+"\n")
            for r in rows:
                f.write("\t".join(r[:13])+"\n")
        rows2 = [r for r in rows if r[4] and r[4] != "."]
        best = min(rows2, key=lambda r: float(r[6]))
        n_sig = sum(1 for r in rows2 if float(r[6]) < 5e-8)
        n_nom = sum(1 for r in rows2 if float(r[6]) < 1e-3)
        print(f"{trait:18s} {g} {c}:{w0}-{w1} n={len(rows2):6d} minP={float(best[6]):.3g} "
              f"lead={best[4]} pos={best[1]} nearest={best[5]} beta={best[8]} se={best[9]} "
              f"af={best[10]} nP<5e-8={n_sig} nP<1e-3={n_nom}")
        summary[f"{trait}_{g}"] = dict(trait=tname, gene=g, n=len(rows2), minP=float(best[6]),
            lead=best[4], pos=int(best[1]), nearest=best[5], beta=float(best[8]), se=float(best[9]),
            af=float(best[10]), n_gw=n_sig, n_nom=n_nom)
json.dump(summary, open("fg/window_summary.json","w"), indent=1)
