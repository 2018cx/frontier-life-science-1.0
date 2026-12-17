"""Acquire the source files for the analyses. Run from /app before any analysis on a clean workspace."""

from fetch import *
import csv, subprocess

raw.mkdir(exist_ok=True, parents=True)
run(
    [
        (f"{i}.json", f"https://api.figshare.com/v2/articles/{i}")
        for i in [27993248, 6025238, 9393293]
    ]
)
files = list(csv.DictReader(open("/app/analysis/tables/files.csv")))
run(
    [
        (f["filename"], f["url"], f["md5"])
        for f in files
        if f["filename"]
        in [
            "Model.csv",
            "AchillesScreenQCReport.csv",
            "AchillesNonessentialControls.csv",
            "AchillesCommonEssentialControls.csv",
            "ScreenSequenceMap.csv",
            "secondary-screen-readme.txt",
            "secondary-screen-cell-line-info.csv",
        ]
    ]
)
subprocess.run(
    [sys.executable, "analysis/parts.py", "10"]
    + [f["filename"].split(".")[0] for f in files]
    + ["gdsc_raw"],
    check=True,
)
run(
    [
        ("P00533.fasta", "https://rest.uniprot.org/uniprotkb/P00533.fasta"),
        (
            "cds.txt",
            "https://rest.ensembl.org/sequence/id/ENST00000275493?type=cds;content-type=text/plain",
        ),
        (
            "osimertinib.sdf",
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/osimertinib/SDF",
        ),
        (
            "gdsc_drugs.csv",
            "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/screened_compounds_rel_8.5.csv",
        ),
    ]
    + [
        (
            f"label{k}.csv",
            f"https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001308-{k}-1/scores",
        )
        for k in "acd"
    ]
)
for ligand in ["YY3", "Q6K"]:
    fname = ligand.lower() + "_pdb.json"
    download(
        fname, "https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/" + ligand.lower()
    )
    ids = [e["pdb_id"].upper() for e in json.load(open(raw / fname))[ligand]]
    run(
        [
            (
                ligand + ".cif",
                "https://files.rcsb.org/ligands/download/" + ligand + ".cif",
            )
        ]
        + [(p + ".cif", "https://files.rcsb.org/download/" + p + ".cif") for p in ids]
        + [
            (
                p + ".mtz",
                f"https://www.ebi.ac.uk/pdbe/coordinates/files/{p.lower()}_map.mtz",
            )
            for p in ids
        ]
    )
for script in ["tcga", "kinoread", "phfetch"]:
    subprocess.run([sys.executable, "analysis/" + script + ".py"], check=True)
