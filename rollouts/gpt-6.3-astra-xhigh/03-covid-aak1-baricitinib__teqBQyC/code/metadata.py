from fetch import *
import re, json


def geo(n):
    base = (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
        + n
        + "&targ=all&form=text&view=brief"
    )
    p = Path("raw/" + n + "_design.txt")
    if not p.exists():
        r = requests.get(base, timeout=70)
        r.raise_for_status()
        lines = [
            s
            for s in r.text.splitlines()
            if s.startswith(
                (
                    "!Sample_title",
                    "^SAMPLE",
                    "!Sample_source_name",
                    "!Sample_characteristics",
                    "!Series_overall_design",
                    "!Sample_organism",
                    "!Sample_description",
                )
            )
        ]
        p.write_text(base + "\n" + "\n".join(lines))
    s = p.read_text()
    print(
        n,
        len(s),
        [x[25:260] for x in s.splitlines() if x.startswith("!Series_overall_design")],
        re.findall("!Sample_title = (.*)", s)[:7],
        flush=True,
    )


ns = sorted(
    set(x[:9] for x in files if x.startswith("GSE"))
    | {"GSE208240", "GSE307418", "GSE240991", "GSE154761"}
)
with cf.ThreadPoolExecutor(3) as pool:
    list(pool.map(geo, ns))
r = requests.get("https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD005336").json()
Path("raw/pride_protocol.json").write_text(
    json.dumps(
        {k: r[k] for k in ["sampleProcessingProtocol", "dataProcessingProtocol"]},
        indent=2,
    )
)
