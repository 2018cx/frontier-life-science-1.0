from acquire import get, concurrent

acc = "NM_000892.5 NM_000128 NM_000505 NM_000506 NM_000131 NM_000133 NM_000504 NM_000893 NM_000301 NM_001102416 NM_000062 NM_002769 NM_000930 NM_000312 NM_000064 NM_000273"
extra = {
    f"{i}.pdb": f"https://files.rcsb.org/download/{i}.pdb"
    for i in "7QOX 7QOT 7F2O 1XX9 1ZHM 1SPJ 8YGY 1RFN 2ANW 6O1G 1ZHR 6T7P".split()
}
extra.update(
    {
        "8W18.cif": "https://files.rcsb.org/download/8W18.cif",
        "garadacimab.json": "https://gsrs.ncats.nih.gov/api/v1/substances/search?q=GARADACIMAB",
        "abseq3.txt": "https://gsrs.ncats.nih.gov/api/v1/substances/search?q=LANADELUMAB",
        "donidalorsen.json": "https://gsrs.ncats.nih.gov/api/v1/substances/search?q=DONIDALORSEN",
        "mrna.fa": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id="
        + ",".join(acc.split())
        + "&rettype=fasta&retmode=text",
    }
)
for id in ("4OGX", "4OGY"):
    extra[id + "_validation.xml.gz"] = (
        f"https://files.rcsb.org/pub/pdb/validation_reports/og/{id.lower()}/{id.lower()}_validation.xml.gz"
    )
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    list(ex.map(get, extra.items()))
