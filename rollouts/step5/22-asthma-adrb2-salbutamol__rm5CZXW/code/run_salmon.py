import json
import subprocess
from pathlib import Path

import pandas as pd


DATA = Path("/app/data")
ANALYSIS = Path("/app/analysis")
QUANT = ANALYSIS / "salmon_quant"
QUANT.mkdir(parents=True, exist_ok=True)
SALMON = ANALYSIS / "salmon-cli-aarch64-unknown-linux-gnu/salmon"

sdrf = pd.read_csv(DATA / "E-GEOD-52778.sdrf.txt", sep="\t")
samples = []
for (run, cell_line, treatment), group in sdrf.groupby(["Comment [ENA_RUN]", "Characteristics [cell line]", "FactorValue [treatment]"]):
    mates = {}
    for _, row in group.iterrows():
        uri = row["Comment [FASTQ_URI]"]
        mate = 1 if uri.endswith("_1.fastq.gz") else 2
        mates[mate] = ANALYSIS / "read_subsets" / f"{run}_{mate}.fastq.gz"
    samples.append({"run": run, "cell_line": cell_line, "treatment": treatment, "mates": mates})

for sample in samples:
    output = QUANT / sample["run"]
    if (output / "quant.genes.sf").exists():
        print("skip", sample["run"], flush=True)
        continue
    command = [
        str(SALMON), "quant", "-i", str(ANALYSIS / "salmon_index"), "-l", "IU",
        "-1", str(sample["mates"][1]), "-2", str(sample["mates"][2]),
        "-g", str(ANALYSIS / "transcript_to_gene.tsv"), "-o", str(output),
        "-p", "4", "--validateMappings",
    ]
    print("quantify", sample["run"], sample["cell_line"], sample["treatment"], flush=True)
    with (ANALYSIS / "results" / f"salmon_{sample['run']}.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
print("completed", len(samples), "samples")
