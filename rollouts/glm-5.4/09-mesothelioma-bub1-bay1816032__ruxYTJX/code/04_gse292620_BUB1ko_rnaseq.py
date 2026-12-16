"""Link 1, perturbation with controls: GEO GSE292620 raw featureCounts (gene-level).
BUB1-knockout vs Renilla-control in three MPM lines (H2052, H2452, H28), 2 replicates each.
Used: the count tables only (no abstract / no author-processed results).
"""
import glob
import json
import numpy as np
import pandas as pd
from scipy import stats

G = "/app/data/raw/gse292620/"
T = "/app/analysis/tables/"
res = {}
SAC = ["BUB1", "BUB1B", "BUB3", "TTK", "MAD1L1", "MAD2L1", "MAD2L2", "CDC20", "KNL1", "CASC5",
       "ZW10", "KNTC1", "ROD1", "ZWILCH", "BOP1", "AURKB", "PLK1", "CDK1", "CCNB1", "KIF11",
       "KIF2C", "CENPE", "CENPF", "TPX2", "BIRC5", "ANLN", "CDCA5", "MAD2L1BP", "RPA3", "PCNA"]

_sym = pd.read_csv(T + "gse292620_gene_symbols.tsv", sep="\t", index_col=0)["symbol"]
INTEREST = [_sym[_sym == g].index[0] for g in ("BUB1", "BUB1B", "BUB3", "MAD2L1", "PLK1", "CDK1", "PCNA", "RPA3")]
all_fc = []
raw_of_interest = {}
for f in sorted(glob.glob(G + "*_counts.txt.gz")):
    line = f.split("_")[1]
    df = pd.read_csv(f, sep="\t", skiprows=1)
    df["gene"] = df.Geneid.str.split(".").str[0]
    df = df[~df.gene.str.contains(";")]          # drop merged multi-gene features
    df = df.drop_duplicates("gene").set_index("gene")
    num = df.columns[df.columns.str.startswith("./")]
    print(line, "count columns:", [c[2:] for c in num], "| genes:", len(df))
    cnt = df[num]
    cnt.columns = [c[2:].replace(".bam", "") for c in num]
    for e in INTEREST:
        if e in cnt.index:
            raw_of_interest[(line, e)] = cnt.loc[e].astype(int).to_dict()
    res.setdefault("columns", {})[line] = cnt.columns.tolist()
    ko = [c for c in cnt.columns if "_g" in c]
    ctl = [c for c in cnt.columns if "Ren" in c]
    lib = cnt.sum()
    logcpm = np.log2((cnt + 0.5) / (lib + 1) * 1e6)
    lfc = logcpm[ko].mean(axis=1) - logcpm[ctl].mean(axis=1)
    # within-group spread for a moderated-ish t-like statistic
    se = np.sqrt(logcpm[ko].var(axis=1, ddof=1) / len(ko) + logcpm[ctl].var(axis=1, ddof=1) / len(ctl))
    t = lfc / (se + 0.1)
    keep = (cnt[ko + ctl].mean(axis=1) >= 20)
    tab = pd.DataFrame({"gene": cnt.index, "mean_count": cnt[ko + ctl].mean(axis=1).values,
                        "log2FC_KO_vs_Ren": lfc.values, "t_like": t.values,
                        "ctrl_logcpm": logcpm[ctl].mean(axis=1).values, "ko_logcpm": logcpm[ko].mean(axis=1).values})[keep.values]
    tab["line"] = line
    all_fc.append(tab)
    print(line, "genes with mean count >= 20:", int(keep.sum()),
          "| |log2FC| > 1: %d up, %d down" % ((tab.log2FC_KO_vs_Ren > 1).sum(), (tab.log2FC_KO_vs_Ren < -1).sum()))

alldf = pd.concat(all_fc)
alldf.to_csv(T + "gse292620_BUB1ko_vs_Ren_log2FC.csv", index=False)
wide = alldf.pivot(index="gene", values="log2FC_KO_vs_Ren", columns="line")

# ---- knockdown validation at the transcript level ----
raw = pd.DataFrame([dict(line=k[0], ensembl=k[1], **v) for k, v in raw_of_interest.items()])
sym = pd.read_csv(T + "gse292620_gene_symbols.tsv", sep="\t", index_col=0)["symbol"]
raw.insert(2, "symbol", raw.ensembl.map(sym))
print("RAW featureCounts for genes of interest (KO columns _g*, control columns Ren*):")
print(raw.to_string())
raw.to_csv(T + "gse292620_raw_counts_genes_of_interest.csv", index=False)
res["raw_counts_genes_of_interest"] = raw.to_dict("records")
val = {}
ens = {}
for g in ("BUB1", "BUB1B"):
    ens[g] = sym[sym == g].index[0]
res["ensembl_ids_used"] = ens
print("Ensembl IDs resolved from NCBI gene_info:", ens)
for g, e in ens.items():
    val[g] = {k: round(v, 2) for k, v in wide.loc[e].to_dict().items()}
print("log2FC KO vs control for BUB1 transcript:", val["BUB1"], "| BUB1B:", val["BUB1B"])
res["log2FC_BUB1_transcript"] = val["BUB1"]
res["log2FC_BUB1B_transcript"] = val["BUB1B"]
res["BUB1_transcript_detected_above_count_filter"] = bool(ens["BUB1"] in set(alldf.gene))
print("BUB1 passes the mean-count>=20 expression filter:", res["BUB1_transcript_detected_above_count_filter"])

# ---- gene-level consistency across the three lines ----
g = pd.read_csv(G + "../gse292620_gene_names.tsv", sep="\t", index_col=0)["symbol"] if False else None
sig = (wide > 0.58).sum(axis=1)
down = (wide < -0.58).sum(axis=1)
res["genes_down_in_all_3_lines"] = int((down == 3).sum())
res["genes_up_in_all_3_lines"] = int((sig == 3).sum())
print("genes with log2FC < -0.58 in all three lines:", res["genes_down_in_all_3_lines"])
print("genes with log2FC > +0.58 in all three lines:", res["genes_up_in_all_3_lines"])

# ---- SAC / mitotic gene set (my own operational list, not a pathway database) ----
names = pd.read_csv(T + "gse292620_gene_symbols.tsv", sep="\t", index_col=0)["symbol"]
w = wide.join(names)
hk = [g for g in ("GAPDH", "ACTB", "TUBB", "RPLP0", "TBP", "HPRT1", "PGK1", "SDHA") if g in set(w.symbol)]
res["housekeeping_mean_log2FC_by_line"] = w[w.symbol.isin(hk)].groupby("symbol")[list(wide.columns)].mean().mean().round(3).to_dict()
print("housekeeping genes, mean log2FC KO vs control per line:", res["housekeeping_mean_log2FC_by_line"])
sac = [s for s in SAC if s in set(w.symbol)]
sac_lfc = w[w.symbol.isin(sac)].set_index("symbol").loc[sac]
print("SAC/mitotic genes, log2FC KO vs control:")
print(sac_lfc.round(2).to_string())
sac_lfc.to_csv(T + "gse292620_SAC_mitotic_genes_log2FC.csv")
mean_sac = sac_lfc.dropna().mean(axis=1)
bg = wide.dropna().mean(axis=1)
res["SAC_set_mean_log2FC"] = round(float(mean_sac.mean()), 3)
res["background_mean_log2FC"] = round(float(bg.mean()), 4)
res["SAC_set_vs_background_mannwhitney_p"] = float(stats.mannwhitneyu(mean_sac, bg, alternative="less").pvalue)
print("SAC/mitotic set mean log2FC %.3f vs all genes %.4f (Mann-Whitney one-sided p = %.3g)"
      % (mean_sac.mean(), bg.mean(), res["SAC_set_vs_background_mannwhitney_p"]))

# ---- correlation between lines (does KO produce a reproducible transcriptomic effect?) ----
wc = wide.dropna().astype(float)
print("genes with finite log2FC in all three lines:", len(wc))
c = wc.corr(method="spearman")
print("Spearman correlation of KO-vs-control log2FC between lines:")
print(c.round(3).to_string())
res["log2FC_spearman_between_lines"] = c.round(3).to_dict()
for a in c.columns:
    for b in c.columns:
        if a < b:
            rho = stats.spearmanr(wc[a], wc[b])
            res.setdefault("pairs", {})[f"{a}_vs_{b}"] = dict(rho=round(float(rho.statistic), 3), p=float(rho.pvalue))
            print(a, b, "rho=%.3f p=%.3g" % (rho.statistic, rho.pvalue))
top = w.assign(mean=wide.mean(axis=1), sd=wide.std(axis=1)).sort_values("mean")
cols = ["symbol"] + list(wide.columns)
top[cols].head(25).round(2).to_csv(T + "gse292620_top_down.csv")
top[cols].tail(25).round(2).to_csv(T + "gse292620_top_up.csv")
top = top.dropna(subset=list(wide.columns))
print("most strongly changed genes (mean over lines):")
print(pd.concat([top[cols].head(12), top[cols].tail(12)]).round(2).to_string())
json.dump(res, open(T + "gse292620_summary.json", "w"), indent=1, default=float)
