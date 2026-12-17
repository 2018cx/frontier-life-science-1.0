"""Restore checked bulk inputs to analysis/raw if absent. Everything else is local."""

from download import Path, run, json, hashlib
import shutil, subprocess, os

raw = Path("raw")
cache = Path("/app/data/bulk")
jobs = []
for manifest, ids in [
    ("depmap.json", {51064568, 51065288, 51064667, 51065321}),
    ("sh_manifest.json", {11489657, 11489699, 11489702, 11489705}),
]:
    for x in json.loads((raw / manifest).read_text()):
        if x["id"] in ids:
            jobs.append((x["name"], x["download_url"], x["computed_md5"]))
for line in (raw / "GSE34499_extra.txt").read_text().splitlines():
    if line.startswith("!Sample_supplementary_file = "):
        u = line.split(" = ")[1].replace("ftp:", "https:")
        jobs.append((u.split("/")[-1], u))
jobs += [
    (
        "HTS384_DOSERESP.csv",
        "https://wiki.nci.nih.gov/download/attachments/998965250/HTS384_DOSERESP.csv?version=3&modificationDate=1790099021997&api=v2",
    ),
    (
        "hgnc.tsv",
        "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    ),
    (
        "AvanaGuideMap.csv",
        "https://ndownloader.figshare.com/files/51063575",
        "380bb5e44d36e16bbc66123e3560e302",
    ),
]
for item in jobs:
    name = item[0]
    src = cache / name
    dest = raw / name
    if not dest.exists() and src.exists():
        shutil.copyfile(src, dest)
run(jobs, 4)
for name, u, *md in jobs:
    file = raw / name
    assert file.exists(), name
    if md:
        assert hashlib.file_digest(file.open("rb"), "md5").hexdigest() == md[0]
for bait in ["BUB1B", "BUB3"]:
    for f in ["proteinGroups", "peptides"]:
        name = f"{bait}_{f}.txt"
        dest = raw / name
        if dest.exists():
            continue
        if (cache / name).exists():
            shutil.copyfile(cache / name, dest)
            continue
        exe = shutil.which("unrar") or "/tmp/data_unrar/usr/bin/unrar-nonfree"
        with dest.with_suffix(".temp").open("wb") as out:
            subprocess.run(
                [exe, "p", "-inul", f"raw/{bait}-IPs_MaxQuant.rar", f + ".txt"],
                stdout=out,
                check=True,
            )
        dest.with_suffix(".temp").rename(dest)
print("Bulk inputs ready")
