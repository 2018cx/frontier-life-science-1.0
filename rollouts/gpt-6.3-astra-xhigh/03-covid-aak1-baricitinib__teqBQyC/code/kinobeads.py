from pathlib import Path
import os, itertools, warnings
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.stats import spearmanr, rankdata

os.chdir(Path(__file__).resolve().parent)
raw = Path("raw")
out = Path("tables")
warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")
conc = np.array([0, 3, 10, 30, 100, 300, 1000, 3000, 30000])
labels = ["DMSO"] + [str(x) + "nM" for x in conc[1:]]
seq = "".join((raw / "AAK1.fa").read_text().splitlines()[1:])
mapping = pd.read_excel(raw / "File_Mapping.xlsx", sheet_name="Samples to raw files")
samples = pd.read_excel(raw / "File_Mapping.xlsx", sheet_name="Sample")
comp = []
detail = []


def read(drug, kind):
    return pd.read_csv(
        next(raw.glob(f"{drug}_{kind}.txt*")), sep="\t", low_memory=False
    )


def matrix(d, key="Intensity "):
    return d[[key + x for x in labels]].to_numpy(float)


def hill(theta, x):
    b, t, c, h = theta
    return b + (t - b) / (1 + (x / c) ** h)


def fit(v, mask=np.ones(9, dtype=bool)):
    z = least_squares(
        lambda t: hill(t, conc[mask]) - v[mask],
        [0.02, 1, 100, 1],
        bounds=([0, 0.5, 0.01, 0.2], [0.5, 1.5, 3e5, 4]),
        max_nfev=5000,
    )
    return np.r_[z.x, 1 - np.sum(z.fun**2) / np.sum((v[mask] - v[mask].mean()) ** 2)]


for drug in ["Baricitinib", "Imatinib", "Tofacitinib"]:
    m = mapping[mapping.Sample_name.str.startswith(drug + " ", na=False)].copy()
    m["Experiment"] = m.Sample_name.str.split().str[-1]
    summ = read(drug, "summary")
    s = summ[summ.Experiment.isin(labels + ["PDPD"])].copy()
    s["Rawfile_name"] = s["Raw file"] + ".raw"
    matched = m.merge(
        s[["Experiment", "Rawfile_name"]], on=["Experiment", "Rawfile_name"]
    )
    print(
        drug,
        "file matches",
        len(matched),
        samples[samples.Experiment_name.eq(drug)].iloc[:, 3].unique(),
    )
    assert len(matched) == 10
    p = read(drug, "proteinGroups")
    p = p[
        ~p[["Reverse", "Potential contaminant", "Only identified by site"]]
        .eq("+")
        .any(axis=1)
        & (p["Unique peptides"] >= 2)
    ].reset_index(drop=True)
    idx = p.index[p["Protein IDs"].eq("Q2M2I8")][0]
    arr = matrix(p)
    lfq = matrix(p, "LFQ intensity ")
    complete = (arr > 0).all(1)
    rawratio = arr / np.where(arr[:, 0:1] > 0, arr[:, 0:1], np.nan)
    scale = np.median(rawratio[complete], axis=0)
    norm = rawratio / scale
    v = norm[idx]
    print(
        "complete background",
        complete.sum(),
        "scale",
        scale.round(3),
        "raw",
        arr[idx].astype(int),
        "normalized",
        v.round(4),
    )
    print("LFQ AAK1", lfq[idx], "LFQ/DMSO", np.round(lfq[idx] / lfq[idx, 0], 4))
    for gene in [
        "AAK1",
        "BMP2K",
        "GAK",
        "STK16",
        "AP2M1",
        "AP2A1",
        "AP2A2",
        "AP2B1",
        "AP2S1",
        "JAK1",
        "JAK2",
        "TYK2",
        "ABL1",
    ]:
        for j in p.index[p["Gene names"] == gene]:
            comp.append([drug, gene, p["Protein IDs"][j], *norm[j]])
    if drug != "Baricitinib":
        continue
    ser = pd.DataFrame(
        {
            "nM": conc,
            "raw": arr[idx],
            "background": scale,
            "normalized": v,
            "LFQ": lfq[idx],
        }
    )
    ser.to_csv(out / "dose.tsv", sep="\t", index=False)
    for method, r in [
        ("scaled", v),
        ("unscaled", rawratio[idx]),
        ("LFQ", lfq[idx] / lfq[idx, 0]),
    ]:
        mask = r > 0
        loo = np.array(
            [fit(r, mask & (np.arange(9) != i))[2] for i in range(9) if mask[i]]
        )
        print(
            method,
            "bottom,top,midpoint_nM,hill,R2",
            fit(r, mask).round(5),
            "LOO midpoint range",
            loo.min(),
            loo.max(),
        )
        detail.append([method, *fit(r, mask), loo.min(), loo.max()])

    # Robust effect: median of three largest doses divided by median of lowest three including vehicle
    def delta(z):
        return np.median(z[:, -3:], axis=1) / np.median(z[:, :3], axis=1)

    z = norm[complete]
    change = delta(z)
    this = delta(v[None, :])[0]
    similar = complete & (arr[:, 0] >= arr[idx, 0] / 2) & (arr[:, 0] <= arr[idx, 0] * 2)
    print(
        "high/low AAK1",
        this,
        "rank incl self",
        (change <= this).sum(),
        "of",
        len(change),
        "background quartiles",
        np.quantile(change, [0.25, 0.5, 0.75]),
        "matched rank",
        (delta(norm[similar]) <= this).sum(),
        "of",
        similar.sum(),
    )
    ranks = rankdata(v) - 5
    t = int(np.dot(ranks, np.arange(-4, 5)))
    perm = np.array(list(itertools.permutations(range(-4, 5))), dtype="int16") @ ranks
    print(
        "spearman",
        spearmanr(conc, v).statistic,
        "one-sided exact",
        sum(perm <= t),
        len(perm),
        (perm <= t).mean(),
    )
    print("PDPD/DMSO raw", p["Intensity PDPD"][idx] / arr[idx, 0])
    pep = read(drug, "peptides")
    pep = pep[
        pep.Proteins.eq("Q2M2I8")
        & pep["Unique (Proteins)"].eq("yes")
        & (pep.PEP <= 0.01)
        & (pep["MS/MS Count"] > 0)
    ].copy()
    pep["start"] = [seq.find(x) + 1 for x in pep.Sequence]
    assert (pep.start > 0).all()
    pep["end"] = pep.start + pep.Sequence.str.len() - 1
    m = matrix(pep) / scale
    pair = (m[:, 0] > 0) & (m[:, 5] > 0)
    med = np.median(m[pair, 5] / m[pair, 0])
    print(
        "peptides",
        len(pep),
        "detected at each dose",
        (m > 0).sum(0),
        "paired 300 nM vs vehicle",
        pair.sum(),
        "decreasing",
        sum(m[pair, 5] < m[pair, 0]),
        "median ratio",
        med,
    )
    for col, i in enumerate(labels):
        pep[i] = m[:, col]
    pep[["Sequence", "start", "end", "PEP", "MS/MS Count"] + labels].to_csv(
        out / "unique_peptides.tsv", sep="\t", index=False
    )
    for loc, sel in [
        ("domain fragment", (pep.start >= 29) & (pep.end <= 330)),
        ("C terminal", pep.start > 365),
    ]:
        sub = sel.to_numpy() & pair
        print(
            loc,
            "pairs",
            sub.sum(),
            "decreasing",
            sum(m[sub, 5] < m[sub, 0]),
            "median",
            np.median(m[sub, 5] / m[sub, 0]),
        )
    # intensity sum for peptide subset is a sensitivity analysis; non-detections contribute no signal
    vals = m.sum(0)
    print(
        "unique sum ratios",
        (vals / vals[0]).round(4),
        "fit",
        fit(vals / vals[0]).round(4),
    )
comp = pd.DataFrame(comp, columns=["drug", "gene", "id"] + labels)
comp.to_csv(out / "comparators.tsv", sep="\t", index=False)
print(
    comp.loc[comp.gene.isin(["AAK1", "BMP2K", "AP2M1", "GAK", "ABL1", "JAK1"])]
    .round(3)
    .to_string(index=False)
)
pd.DataFrame(
    detail, columns="method bottom top midpoint_nM slope R2 loo_low loo_high".split()
).to_csv(out / "hill.tsv", sep="\t", index=False)
