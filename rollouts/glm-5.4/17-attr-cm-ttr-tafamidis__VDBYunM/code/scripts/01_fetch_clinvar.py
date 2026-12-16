"""Fetch all ClinVar variation records returned by esearch 'TTR[gene]' (NCBI
E-utilities) and store the raw VCV XML. Small batches with curl --retry because
the server drops long responses. Retrieval only; parsing is 02_parse_clinvar.py
(records for other genes that the search returned are filtered out there)."""
import subprocess
import time

ids = open("/app/data/raw/clinvar/ids.txt").read().split()
got = 0
with open("/app/data/raw/clinvar/TTR_clinvar_vcv.xml", "w") as out:
    out.write("<ClinVarFetch>\n")
    for i in range(0, len(ids), 20):
        batch = ids[i:i + 20]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar"
               "&rettype=vcv&retmode=xml&isvariantobject=false&id=" + ",".join(batch))
        n = 0
        for attempt in range(5):
            r = subprocess.run(["curl", "-s", "-m", "180", "--retry", "3", url],
                               capture_output=True)
            xml = r.stdout.decode(errors="replace")
            n = xml.count("<VariationArchive ")
            if n == len(batch):
                break
            time.sleep(3)
        out.write(xml)
        got += n
        print(i, len(xml), n, "/", len(batch), flush=True)
        time.sleep(0.5)
    out.write("\n</ClinVarFetch>\n")
print("archives written:", got, "of", len(ids))
