"""Replay the quantitative work with Python 3.12; use --fetch to populate /app/data/raw."""

from fetch import A, D, L, many
from pathlib import Path
import sys, subprocess, hashlib

if "--fetch" in sys.argv:
    urls = {}
    for row in (A / "inputs.tsv").read_text().splitlines():
        name, size, sha, url = row.split("\t")
        urls[name] = url
    many(
        {
            k: v
            for k, v in urls.items()
            if k
            not in [
                "OmicsSomaticMutations.csv",
                "OmicsCNSegmentsProfile.csv",
                "CRISPRGeneEffect.csv",
            ]
        },
        3,
    )
    from whole import getfile

    for k in [
        "OmicsSomaticMutations.csv",
        "OmicsCNSegmentsProfile.csv",
        "CRISPRGeneEffect.csv",
    ]:
        getfile(k)
    for k in ["getmut", "getcounts"]:
        subprocess.run([sys.executable, str(A / (k + ".py"))], check=True)
for (
    k
) in "tumours replicate selection models fullcheck ko cn parents prism inspect_rppa hms rna overlap bypass structure verify figures".split():
    print(k, flush=True)
    with (L / (k + ".txt")).open("w") as out:
        subprocess.run([sys.executable, str(A / (k + ".py"))], stdout=out, check=True)
