from fetch import D, A
import json, pandas as pd, numpy as np
from Bio import SeqIO
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint

cds = SeqIO.read(D / "BRAFcds3.fa", "fasta").seq
canon = SeqIO.read(D / "BRAF.fasta", "fasta").seq
print("translation matches UniProt", cds.translate(to_stop=True) == canon)
print("bases 1798:1800", cds[1797:1800], cds[1797:1800].translate())
print(
    "mutated reverse-strand A>T => T>A in coding sequence",
    cds[1797] + "A" + cds[1799],
    (cds[1797:1798] + "A" + cds[1799:1800]).translate(),
)
print(
    "reference local trinucleotide containing 1799 and coding T>A opportunities",
    cds[1797:1800],
    cds.count("GTG"),
)
for s in ["skcm_yale", "skcm_broad", "skcm_dfci_2015", "skcm_mskcc_2014"]:
    read = lambda k: json.load(open(D / f"{s}-{k}.json"))
    ss = read("samples")["sampleIds"]
    clin = pd.DataFrame(read("clin"))
    clin = (
        clin[clin.clinicalAttributeId == "ONCOTREE_CODE"].set_index("sampleId").loc[ss]
    )
    y = clin[clin.value == "SKCM"].sort_index().drop_duplicates("patientId").copy()
    b = pd.DataFrame(read("BRAF"))
    n = pd.DataFrame(read("NRAS"))
    print(
        s,
        "n sequenced",
        len(ss),
        "n retained",
        len(y),
        "protein changes",
        b.proteinChange.value_counts().head().to_dict(),
    )
    y["E"] = y.index.isin(b[b.proteinChange == "V600E"].sampleId)
    y["N"] = y.index.isin(
        n[n.proteinChange.str.match("^(G12|G13|Q61)[A-Z]$", na=False)].sampleId
    )
    ct = pd.crosstab(y.E, y.N)
    print(
        "V600E",
        y.E.sum(),
        y.E.mean(),
        proportion_confint(y.E.sum(), len(y), method="wilson"),
        "counts",
        ct.values.tolist(),
        fisher_exact(ct),
    )
    y[["patientId", "E", "N"]].to_csv(A / "tables" / f"{s}_rep.csv")
