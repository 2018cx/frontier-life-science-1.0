from fetch import A, D
from Bio import SeqIO
from scipy.stats import binom
import numpy as np, pandas as pd

seq = SeqIO.read(D / "BRAFcds3.fa", "fasta").seq
same = [i // 3 + 1 for i in range(0, len(seq) - 2, 3) if seq[i : i + 3] == "GTG"]
print("GTG codons", len(same), same)
y = pd.read_csv(A / "tables/TCGA_BRAF_calls.csv")
print(
    "all V>E",
    y[y.proteinChange.str.match(r"^V[0-9]+E$")].proteinChange.value_counts().to_dict(),
)
print(
    "calls at reference GTG sites",
    y[y.proteinPosStart.isin(same)].proteinChange.value_counts().head(12),
)
for factor in [1, 10, 100]:
    p = factor / (factor + len(same) - 1)
    print(
        factor,
        "fold elevated opportunity at a codon: probability any one takes all 158, upper bound",
        len(same) * binom.sf(157, 158, p),
    )
