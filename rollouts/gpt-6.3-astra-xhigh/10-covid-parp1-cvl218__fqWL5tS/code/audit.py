from pathlib import Path
import os, re, json, hashlib, importlib.metadata as md
import pandas as pd, numpy as np

os.chdir(Path(__file__).resolve().parent)
rows = []
for p in sorted(Path("raw").iterdir()):
    n = p.name
    url = None
    if re.match(r"GSE(145926|147507|152418|157103|171110|14795[5-8])", n):
        g = n[:9]
        sub = "matrix" if "matrix" in n else "suppl"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:6]}nnn/{g}/{sub}/{n}"
    elif n.startswith("PXD") and n.endswith((".txt", ".csv")) and "evidence" not in n:
        acc, fn = n.split("_", 1)
        entry = next(
            x for x in json.load(open("raw/" + acc + ".json")) if x["fileName"] == fn
        )
        url = next(
            l["value"]
            for l in entry["publicFileLocations"]
            if l["value"].startswith("ftp:")
        ).replace("ftp:", "https:")
        assert hashlib.sha1(p.read_bytes()).hexdigest() == entry["checksum"]
    elif n == "hgnc_complete_set.txt":
        url = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
    elif n == "trial_phase.json":
        url = "https://clinicaltrials.gov/api/v2/studies?query.intr=CVL218%20OR%20CVL-218%20OR%20mefuparib&fields=NCTId,Phase,OverallStatus,InterventionName&pageSize=80"
    elif n == "mouse_archs4_counts.tsv.gz":
        url = "https://s3.dev.maayanlab.cloud/archs4/files/mouse_gene_v2.5.h5#subset_by_extract.py"
    elif n.startswith("assay_ids_"):
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
            + p.stem.split("_")[-1]
            + "/aids/JSON"
        )
    if url:
        rows.append((str(p), url))
for p in sorted(Path("structure").iterdir()):
    n = p.name
    url = None
    if n in [v + ".pdb" for v in "7KK3 7KK4 7KK5 4ZZZ 5DSY 6BHV 8TNB".split()]:
        url = "https://files.rcsb.org/download/" + n
    if n.endswith("_ideal.sdf") and n[:3] in ["09L", "2YQ", "3JD", "IQM", "FSU"]:
        url = "https://files.rcsb.org/ligands/download/" + n
    if n == "P09874.fasta":
        url = "https://rest.uniprot.org/uniprotkb/" + n
    if n.startswith(("cid_", "name_")):
        url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/" + n.replace(
            "_", "/"
        )
    if url:
        rows.append((str(p), url))


def digest(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


manifest = pd.DataFrame(
    [(p, url, Path(p).stat().st_size, digest(p)) for p, url in rows],
    columns=["file", "source", "bytes", "sha256"],
)
manifest.to_csv("sources.tsv", sep="\t", index=False)
print("manifest", len(manifest), "files, SHA1 verified for included PRIDE data")
print(manifest.file.to_list())
print("registered", json.load(open("raw/trial_phase.json")))
Path("requirements.txt").write_text(
    "".join(
        f"{k}=={md.version(k)}\n"
        for k in "numpy pandas scipy statsmodels rdkit biopython h5py matplotlib meeko gemmi requests".split()
    )
)
x = pd.read_csv("results/poses.tsv", sep="\t")
t = x[(x.pdb != "5DSY") & (x["rank"] == 1)]
native = t[t.rms.notna()]
print("native rank1 <2", sum(native.rms < 2), "of", len(native))
print(
    "best per structure",
    native.loc[native.groupby("pdb").score.idxmin(), ["pdb", "lig", "score", "rms"]]
    .round(3)
    .to_string(index=False),
)
for lig, v in t[t.rms.isna()].groupby("lig"):
    print(
        lig,
        len(v),
        "gly1",
        (v.O_GlyN <= 3.5).sum(),
        "gly2",
        (v.N_GlyO <= 3.5).sum(),
        "ser",
        (v.O_SerOG <= 3.5).sum(),
        "triple",
        v.anchor.sum(),
        "DQV <2",
        (v.DQV_amide_rms < 2).sum(),
    )
