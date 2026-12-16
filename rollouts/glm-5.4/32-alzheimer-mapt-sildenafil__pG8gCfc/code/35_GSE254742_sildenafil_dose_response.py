"""GSE254742: AD-patient iPSC-derived neurons treated with sildenafil (0,10,25,50,75,100 uM; duplicate wells; 5 days).
Raw featureCounts -> CPM -> dose-response. Tests whether sildenafil changes MAPT / tau-pathway genes at the mRNA level,
and whether high-dose effects look like a general stress/toxicity response. Transcript-level only: cannot show direct binding."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/app/analysis"); import net
from scipy import stats
net.install()
net.download("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz", "/app/data/raw/Homo_sapiens.gene_info.gz", min_bytes=1000)
gi = pd.read_csv("/app/data/raw/Homo_sapiens.gene_info.gz", sep="\t", dtype=str, low_memory=False)
sym = dict(zip(gi["GeneID"], gi["Symbol"]))
cnt = pd.read_excel("/app/data/raw/GSE254742_raw_counts.xlsx", sheet_name="raw_counts").set_index("Entrez Gene ID")
cnt.index = cnt.index.astype(str)
doses = {"S1": 0, "S7": 0, "S2": 10, "S8": 10, "S3": 25, "S9": 25, "S4": 50, "S10": 50, "S5": 75, "S11": 75, "S6": 100, "S12": 100}
dose = pd.Series({c: doses[c.split("_")[-1]] for c in cnt.columns})
cpm = cnt / cnt.sum(0) * 1e6
logc = np.log2(cpm + 1)
# collapse duplicate symbols by max mean
sym_s = pd.Series([sym.get(i) for i in cnt.index], index=cnt.index)
keep = sym_s.notna()
logc = logc[keep.values]; sym_s = sym_s[keep]
logc["__s"] = sym_s.values; logc["__m"] = logc.drop(columns="__s").mean(1)
logc = logc.sort_values("__m", ascending=False).drop_duplicates("__s").set_index("__s").drop(columns="__m")
print("genes:", logc.shape, "library sizes (M):", (cnt.sum(0) / 1e6).round(1).to_dict())
res = {}
ctrl = logc[dose[dose == 0].index]
for d in [10, 25, 50, 75, 100]:
    trt = logc[dose[dose == d].index]
    fc = trt.mean(1) - ctrl.mean(1)
    # variance-moderated t-test (limma-style): per-gene within-group variance shrunk toward the global median
    s2_g = (trt.var(1, ddof=1) + ctrl.var(1, ddof=1)) / 2
    d0 = 4.0; s0_2 = float(s2_g[(ctrl.mean(1) > 1)].median())
    s2_post = (d0 * s0_2 + 2 * s2_g) / (d0 + 2)
    t = fc / np.sqrt(s2_post * (1 / 2 + 1 / 2))
    p = 2 * stats.t.sf(np.abs(t), df=d0 + 2)
    res[d] = pd.DataFrame({"log2FC": fc, "p": p, "t": t}, index=logc.index)
    from statsmodels.stats.multitest import multipletests
    res[d]["q"] = multipletests(p, method="fdr_bh")[1]
genes = ["MAPT", "APP", "BACE1", "PSEN1", "GSK3B", "CDK5", "CDK5R1", "MARK1", "MARK2", "MARK4", "FYN", "PPP2CA", "PPP2CB", "PPP3CA", "PPP3CB", "PPP1CA",
         "PDE5A", "PDE2A", "PDE3A", "PDE4B", "PRKG1", "PRKG2", "GUCY1A2", "GUCY1B2", "NOS1",
         "SYT1", "RBFOX3", "SLC17A7", "MAP2", "TUBB3", "NEFL", "STMN2",
         "HSPA1A", "HSPA1B", "HSPA6", "HSPB1", "HSP90AA1", "DDIT3", "ATF3", "GADD45A", "GADD45B", "JUN", "FOS", "HMOX1", "SQSTM1", "BAG3", "STUB1",
         "BECN1", "MAP1LC3B", "TFEB", "LAMP1", "CTSD", "CDKN1A", "BAX", "CASP3"]
genes = [g for g in genes if g in logc.index]
tab = pd.DataFrame({"ctrl_log2cpm": ctrl.mean(1)})
for d in res: tab[f"fc_{d}"] = res[d]["log2FC"]; tab[f"q_{d}"] = res[d]["q"]
print("\nSildenafil dose-response, log2FC vs DMSO (q<0.05 in parentheses marked *)")
out = tab.loc[genes, ["ctrl_log2cpm"] + [f"fc_{d}" for d in res]].copy()
for d in res: out[f"q_{d}"] = tab.loc[genes, f"q_{d}"]
print(out.round(2).to_string())
out.to_csv("/app/analysis/tables/GSE254742_sildenafil_dose_response_selected_genes.csv")
# DEG counts
print("\nDEGs vs DMSO (|log2FC|>1 & q<0.05):", {d: int(((res[d]["q"] < 0.05) & (res[d]["log2FC"].abs() > 1)).sum()) for d in res})
print("DEGs (q<0.05 only):", {d: int((res[d]["q"] < 0.05).sum()) for d in res})
# correlation of dose-response profiles with stress genes and neuronal genes
stress = [g for g in ["HSPA1A", "HSPA1B", "HSPA6", "DDIT3", "ATF3", "JUN", "FOS", "GADD45A", "GADD45B"] if g in logc.index]
neur = [g for g in ["SYT1", "RBFOX3", "SLC17A7", "MAP2", "TUBB3", "NEFL", "STMN2", "SNAP25", "UNC13A"] if g in logc.index]
top = {}
for d in res:
    sig = res[d][(res[d]["q"] < 0.05)].index
    fc = res[d].loc[sig, "log2FC"]
    stress_score = fc.reindex(stress).mean(); neur_score = fc.reindex(neur).mean()
    print(f"{d} uM: n_sig={len(sig)}, mean log2FC of stress genes={stress_score:.2f}, of neuronal genes={neur_score:.2f}, MAPT log2FC={res[d].loc['MAPT','log2FC']:.2f} (q={res[d].loc['MAPT','q']:.3f})")
    res[d].to_csv(f"/app/analysis/tables/GSE254742_sildenafil_{d}uM_vs_DMSO_all_genes.csv")
