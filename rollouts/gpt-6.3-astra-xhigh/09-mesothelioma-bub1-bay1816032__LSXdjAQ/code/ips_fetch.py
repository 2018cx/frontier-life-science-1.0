from download import *
import subprocess

jobs = []
for x in json.loads(Path("raw/PXD012235.json").read_text()):
    if x["fileName"].endswith((".rar", ".tsv")):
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
run(jobs)
for bait in ["BUB1B", "BUB3"]:
    for f in ["proteinGroups", "peptides"]:
        path = Path(f"raw/{bait}_{f}.txt")
        subprocess.run(
            [
                "/tmp/data_unrar/usr/bin/unrar-nonfree",
                "p",
                "-inul",
                f"raw/{bait}-IPs_MaxQuant.rar",
                f + ".txt",
            ],
            stdout=path.open("wb"),
            check=True,
        )
        print(path, path.stat().st_size)
        cols = path.open().readline().split("\t")
        print(
            [i for i in cols if i.startswith("Intensity ")][:26]
            if f == "proteinGroups"
            else cols[:12]
        )
