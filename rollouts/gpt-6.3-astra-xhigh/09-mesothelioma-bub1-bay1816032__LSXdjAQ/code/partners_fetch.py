from download import *

jobs = []
for x in json.loads(Path("raw/PXD031872.json").read_text()):
    if x["fileName"].endswith((".csv", ".xlsx")):
        jobs.append(
            (
                x["fileName"],
                next(
                    v["value"]
                    for v in x["publicFileLocations"]
                    if v["value"].startswith("ftp:")
                ).replace("ftp:", "https:"),
            )
        )
jobs += [
    (i + ".cif", "https://files.rcsb.org/download/" + i.upper() + ".cif")
    for i in ["7b1f", "7b1h", "7b1j"]
] + [
    (i + ".fasta", "https://rest.uniprot.org/uniprotkb/" + i + ".fasta")
    for i in ["Q9Y6D9", "Q13257", "Q12834"]
]
run(jobs, 4)
