from fetch import A, D, L
import hashlib, importlib.metadata as md, json

use = "BRAF.fasta BRAFcds3.fa 032.sdf drug.txt 42611257.sdf skcm2.json skcm_clin.json NCT01006980.json trialelig.json NCT00405587.json depmap25.json prism9393293.json AchillesCommonEssentialControls.csv AchillesNonessentialControls.csv AchillesScreenQCReport.csv ScreenSequenceMap.csv guide-test OmicsDefaultModelProfiles.csv Model.csv prism_mfi.csv prism_reps.csv secondary-screen-cell-line-info.csv secondary-screen-readme.txt small_molecules.sdf Scan.xls probe.xls proteins.xlsx cells.xlsx Screen20217_ViabilityApoptosis.xls Screen20218_RPPA.xls A375.gz MMACSF.gz COLO858.gz Hermes.gz hgnc.txt GPL570.gz GPL10558.gz CRISPRko.gz CRISPRa.gz".split()
use += [f"GSE{x}.gz" for x in [99898, 50509, 136615, 148552, 209769, 87641, 316133]]
use += [
    x + y for x in ["3og7", "4rzv", "5hes"] for y in [".pdb", "-sf.cif", "-val.xml.gz"]
]
use += ["skcm_" + x + ".json" for x in ["BRAF", "NRAS", "TP53", "TTN", "NF1"]]
use += [
    x + "_" + y + ".json" for x in ["uvm", "thca", "luad"] for y in ["samples", "BRAF"]
]
use += [
    x + "-" + y + ".json"
    for x in ["skcm_yale", "skcm_broad", "skcm_dfci_2015", "skcm_mskcc_2014"]
    for y in ["samples", "clin", "BRAF", "NRAS"]
]
urls = {
    t[0]: t[2]
    for t in [l.split("\t") for l in (L / "sources.tsv").read_text().splitlines()]
}
for f in json.load(open(D / "depmap25.json"))["files"]:
    if f["id"] in [51064667, 51065333, 51065732]:
        urls[f["name"]] = f["download_url"]
        use.append(f["name"])
with (A / "inputs.tsv").open("w") as out:
    for k in sorted(use):
        with (D / k).open("rb") as src:
            print(
                k,
                (D / k).stat().st_size,
                hashlib.file_digest(src, "sha256").hexdigest(),
                urls[k],
                file=out,
                sep="\t",
            )
print("input files", len(use))
print("raw guide byte ranges from file 51064568")
with (A / "guide_ranges.tsv").open("w") as out:
    for f in sorted((D / "slices").glob("51064568_*")):
        print(f.name, hashlib.sha256(f.read_bytes()).hexdigest(), file=out, sep="\t")
with (A / "requirements.txt").open("w") as out:
    for (
        k
    ) in "pandas numpy requests scipy statsmodels rdkit gemmi biopython xlrd openpyxl matplotlib".split():
        print(k + "==" + md.version(k), file=out)
