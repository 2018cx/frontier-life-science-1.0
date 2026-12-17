from models import *
from statsmodels.formula.api import ols

model = pd.read_csv(D / "Model.csv", index_col="ModelID")
ko = pd.read_csv(T / "braf_cn.csv", index_col=0)
print("engineered", model.loc[ko.index].EngineeredModel.value_counts(dropna=False))
k = ko[model.loc[ko.index].EngineeredModel.isna()]
print("parental lines", len(k), k.PatientID.nunique())
for gene in [
    "BRAF",
    "NRAS",
    "RAF1",
    "MAP2K1",
    "MAP2K2",
    "MAPK1",
    "MAPK3",
    "CommonEssential",
    "Nonessential",
    "RHEB",
    "ctrlSpread",
]:
    contrast(k, gene)
print("SKCM")
contrast(k[k.OncotreeCode == "SKCM"], "BRAF")
print("NRAS hotspots only")
contrast(k[k.group != "neither"], "NRAS")
print("neither")
contrast(k[k.group != "Nhot"], "BRAF")
fit = ols("BRAF ~ E + BRAFseg + CommonEssential + ctrlSpread", k).fit(cov_type="HC3")
print(fit.params, fit.conf_int())
print("BRAF guides")
gg = pd.read_csv(T / "guides.csv", index_col=0)
sc = pd.read_csv(T / "guide_lfc.csv", index_col=0)
print(
    "guide n for reported genes",
    gg[
        gg.symbol.isin("MAPK1 MAPK3 MAP2K1 MAP2K2 BRAF NRAS RAF1".split())
    ].symbol.value_counts(),
)
for i in gg[gg.symbol == "BRAF"].index:
    contrast(k.join(sc[[i]]), i)
print("strict and broad model concordance")
p = pd.read_csv(T / "prism.csv", index_col=0).filter(regex="MTS010")
j = k.join(p).dropna(subset=["vemurafenib_MTS010"])
print(len(j))
print(j.groupby("genotype").size())
print(j[["BRAF", "vemurafenib_MTS010"]].corr(method="spearman"))
j.to_csv(T / "joined_parents.csv")
for u in [j, j[j.genotype == "E"], j[j.genotype == "WT"]]:
    print(len(u), spearmanr(u.BRAF, u.vemurafenib_MTS010))
print("assay controls")
print(pd.crosstab(k.genotype, k.BRAF < -0.5))
print("drug comparator effects on same models")
df = m[m.mel].join(p, how="inner")
df["V_minus_P"] = df.vemurafenib_MTS010 - df.paclitaxel_MTS010
contrast(df, "V_minus_P")
