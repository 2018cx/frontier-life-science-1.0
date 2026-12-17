from tissue import *
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def metadata(i):
    info = {}
    for line in gzip.open(raw / f"m{i}.gz", "rt"):
        if line.startswith("!series_matrix_table_begin"):
            break
        if not line.startswith("!Sample_"):
            continue
        k, *v = next(csv.reader([line], delimiter="\t"))
        if "characteristics_ch1" in k:
            k = v[0].split(":")[0]
            v = [x.split(": ", 1)[-1] for x in v]
        info[k.replace("!Sample_", "")] = v
    return pd.DataFrame(info)


q = metadata(135)
q = q[q.library_strategy == "RNA-Seq"].set_index("description")
assert q.index.is_unique
mat = select("heart135.gz", 9)
print("135 transcript rows", mat.groupby("gene_name").size().to_dict())
d = mat.groupby("gene_name")[q.index].sum().T
q = q.join(d)
q["EF"] = pd.to_numeric(q["lvef (%)"], errors="coerce")
q["label"] = np.select(
    [
        (q.source_name_ch1 == "Heart failure") & (q.EF <= 40),
        q.source_name_ch1 == "Healthy donor",
    ],
    ["HFrEF", "donor"],
    default="excluded",
)
print(
    q.groupby("label")
    .agg(
        n=("title", "size"),
        EFmin=("EF", "min"),
        EFmax=("EF", "max"),
        stage=("nyha", "unique"),
        diagnosis=("diagnosis", "unique"),
    )
    .to_string()
)
print("exclusions", q[q.label == "excluded"].EF.tolist())
genes1 = ["SLC5A2", "SLC5A1", "TNNT2", "NPPB", "NPPA", "PDZK1IP1"]
q = q[
    ["geo_accession", "label", "EF", "nyha", "Sex", "age", "rin"]
    + [g for g in genes1 if g in q]
]
q.to_csv(T / "heart135.tsv", sep="\t")


def cmp(a, case, control, units, adjust=False):
    print(case, control, units)
    a = a.copy()
    a["age"] = pd.to_numeric(a.age, errors="coerce")
    a["case"] = a.label.eq(case).astype(int)
    a = a[a.label.isin([case, control])]
    res = []
    for g in genes1:
        if g not in a:
            print(g, "missing")
            continue
        x = a.loc[a.case == 1, g]
        y = a.loc[a.case == 0, g]
        p = st.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic").pvalue
        row = [
            g,
            len(x),
            len(y),
            sum(x > 0),
            sum(y > 0),
            x.median(),
            y.median(),
            x.max(),
            y.max(),
            p,
        ]
        if adjust:
            a["measurement"] = a[g] if "voom" in units else np.log2(1 + a[g])
            fit = smf.ols("measurement~case+age+C(Sex)", data=a).fit(cov_type="HC3")
            row += [
                fit.nobs,
                fit.params["case"],
                *fit.conf_int().loc["case"].values,
                fit.pvalues["case"],
            ]
        res.append(row)
    df = pd.DataFrame(
        res,
        columns=[
            "gene",
            "n1",
            "n0",
            ">01",
            ">00",
            "median1",
            "median0",
            "max1",
            "max0",
            "MWp",
        ]
        + (["fitn", "B", "low", "high", "Padj_cov"] if adjust else []),
    )
    print(df.to_string(index=False, float_format=lambda x: f"{x:.5g}"))
    return df


cmp(q, "HFrEF", "donor", "summed transcript FPKM")
print("HFrEF all zero detection bound", 1 - 0.05 ** (1 / sum(q.label == "HFrEF")))
print(
    "135 adult only counts", q[q.age.astype(int) >= 18].label.value_counts().to_dict()
)
md = metadata(116).set_index("title")
mat = select("heart.gz", 1)
gmap = dict(zip(mat.Gene, mat.Common_name))
d = mat.set_index("Common_name").drop(columns="Gene").T
assert set(md.index) == set(d.index)
md = md.join(d)
md["label"] = md.disease
md[["label", "age", "Sex"] + genes1].to_csv(T / "heart116.tsv", sep="\t")
for key in ["dilated cardiomyopathy", "ischemic cardiomyopathy"]:
    cmp(md, key, "non-failing", "RPKM", True)
md["label"] = md.disease.replace(
    {"ischemic cardiomyopathy": "failing", "dilated cardiomyopathy": "failing"}
)
cmp(md, "failing", "non-failing", "RPKM", True)
# Sensitivity: two libraries have extreme TNNT2 sentinel values in the source matrix.
print(
    "GSE116250 sensitivity removing sentinel TNNT2 libraries",
    md.index[md.TNNT2 == 999999999].tolist(),
)
cmp(md[md.TNNT2 != 999999999], "failing", "non-failing", "RPKM", True)
md = metadata(141).set_index("title")
data = {}
with tarfile.open(raw / "h141.tar") as tar:
    for member in tar:
        f = gzip.open(tar.extractfile(member), "rt")
        title = next(csv.reader([next(f)]))[1]
        assert title not in data
        data[title] = {
            gmap[g]: float(y)
            for line in f
            if (g := line[1:16]) in gmap
            for y in [line.split(",")[-1]]
        }
d = pd.DataFrame(data).T
assert set(d.index) == set(md.index)
md = md.join(d)
md["label"] = md.etiology
print("141 values", d.count().to_dict())
md[["label", "age", "Sex"] + list(d.columns)].to_csv(T / "heart141.tsv", sep="\t")
cmp(md, "Dilated cardiomyopathy (DCM)", "Non-Failing Donor", "SVA/voom", True)
