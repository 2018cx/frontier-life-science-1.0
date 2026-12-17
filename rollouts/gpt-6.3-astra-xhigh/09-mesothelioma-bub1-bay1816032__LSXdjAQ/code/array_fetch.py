from download import *
import re

names = Path("raw/GSE34499_extra.txt").read_text().splitlines()
f = [
    l.split(" = ")[1].replace("ftp:", "https:")
    for l in names
    if l.startswith("!Sample_supplementary")
]
jobs = [(l.split("/")[-1], l) for l in f]
jobs.extend(
    [
        (
            f"GPL{g}.gz",
            f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL{g[0]}nnn/GPL{g}/annot/GPL{g}.annot.gz",
        )
        for g in ["1708", "4133"]
    ]
)
run(jobs, 4)
