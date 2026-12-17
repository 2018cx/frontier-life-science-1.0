from models import *
import statsmodels.formula.api as smf

seg = pd.read_csv(D / "OmicsCNSegmentsProfile.csv", dtype={"Chromosome": str})
pos = 140753336
s = (
    seg[(seg.Chromosome == "7") & (seg.Start <= pos) & (seg.End >= pos)]
    .sort_values(["ProfileID", "NumProbes"])
    .drop_duplicates("ProfileID", keep="last")
    .set_index("ProfileID")
)
w = pd.read_csv(T / "ko.csv", index_col=0).join(
    s[["SegmentMean", "NumProbes"]].rename(
        columns={"SegmentMean": "BRAFseg", "NumProbes": "BRAFprobes"}
    ),
    on="dna",
)
w["E"] = (w.genotype == "E").astype(int)
w = w[w.mel & w.genotype.isin(["E", "WT"]) & w.BRAFseg.notna()]
print(w.groupby("genotype").BRAFseg.describe())
w.to_csv(T / "braf_cn.csv")
for f in ["BRAF ~ E + BRAFseg", "BRAF ~ E + BRAFseg + CommonEssential + ctrlSpread"]:
    fit = smf.ols(f, donor(w)).fit(cov_type="HC3")
    print(f, fit.nobs, fit.params, fit.conf_int())
print("without segment >1.5")
contrast(w[w.BRAFseg <= 1.5], "BRAF")
# rank across a full fitness screen, as sensitivity check on same and complementary data
ge = pd.read_csv(D / "CRISPRGeneEffect.csv", index_col=0)
ge.columns = ge.columns.str.split(" ").str[0]
da = m[m.mel & (m.genotype != "other")].join(ge, how="inner")
gen = "BRAF NRAS RAF1 MAPK1 MAPK3 MAP2K1 MAP2K2".split()
da[list(m.columns) + gen].to_csv(T / "crispr_corrected.csv")
for a in (da, da[da.OncotreeCode == "SKCM"]):
    print("all labels" if len(a) == len(da) else "specific label")
    x = donor(a).set_index(["genotype", "PatientID"])[ge.columns]
    d = x.groupby(level=0).mean()
    diff = (d.loc["E"] - d.loc["WT"]).sort_values()
    print("rank by mean difference", diff.head(6))
    print("BRAF rank", (diff.rank())["BRAF"], "of", len(diff))
    for gene in gen:
        contrast(a, gene)
