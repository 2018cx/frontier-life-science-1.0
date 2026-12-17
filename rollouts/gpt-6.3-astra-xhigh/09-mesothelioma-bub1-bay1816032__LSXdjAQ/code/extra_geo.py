from download import *
import re

ids = [
    210310,
    94415,
    120414,
    120413,
    63966,
    48855,
    34499,
    30793,
    253973,
    310501,
    125185,
    135784,
    29370,
    2549,
    15309,
    99362,
    48298,
]


def look(i):
    try:
        u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{i}&targ=all&form=text&view=brief"
        if Path(f"raw/GSE{i}_sample.txt").exists():
            lines = (
                Path(f"raw/GSE{i}.txt").read_text().splitlines()
                + Path(f"raw/GSE{i}_sample.txt").read_text().splitlines()
            )
        else:
            r = requests.get(u, timeout=35)
            lines = r.text.splitlines()
            s = [
                l
                for l in lines
                if l.startswith(
                    (
                        "^SAMPLE",
                        "!Sample_title",
                        "!Sample_characteristics",
                        "!Sample_source",
                        "!Sample_supplementary",
                        "!Sample_data_processing",
                        "!Series_supplementary",
                        "!Series_platform",
                    )
                )
            ]
            Path(f"raw/GSE{i}_extra.txt").write_text("\n".join(s))
        t = [x.split(" = ")[1] for x in lines if x.startswith("!Sample_title")]
        fs = [x.split("/")[-1] for x in lines if x.startswith("!Series_supplementary")]
        c = list(
            dict.fromkeys(
                l.split(" = ")[1] for l in lines if l.startswith("!Sample_source")
            )
        )
        print(i, len(t), fs[:3], t[:1], t[-1:], c[:2], c[-1:], flush=True)
    except Exception as e:
        print(i, repr(e))


with cf.ThreadPoolExecutor(2) as t:
    list(t.map(look, ids))
