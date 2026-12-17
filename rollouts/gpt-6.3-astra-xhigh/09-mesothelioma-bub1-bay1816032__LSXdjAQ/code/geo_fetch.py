from download import *
import re

ids = [
    292620,
    345768,
    195568,
    168340,
    135784,
    116000,
    302321,
    301957,
    279871,
    222376,
    17118,
    29370,
    29383,
    29211,
    28814,
    28709,
]
for i in ids:
    try:
        u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{i}&targ=gse&form=text&view=brief"
        r = requests.get(u, timeout=15)
        s = [
            l
            for l in r.text.splitlines()
            if l.startswith(
                (
                    "!Series_sample_id",
                    "!Series_supplementary_file",
                    "!Series_platform_id",
                )
            )
        ]
        assert len(s)
        gs = [x.split(" = ")[1] for x in s if "sample_id" in x]
        fs = [x.split("/")[-1] for x in s if "supplementary" in x]
        print(i, len(gs), fs[:5], flush=True)
        Path(f"raw/GSE{i}.txt").write_text("\n".join(s))
        if i == 292620:
            run(
                [
                    (
                        x,
                        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292620/suppl/"
                        + x,
                    )
                    for x in fs
                ]
            )
        if len(gs) < 300:
            r = requests.get(u.replace("targ=gse", "targ=all"), timeout=25)
            s = [
                l
                for l in r.text.splitlines()
                if l.startswith(
                    (
                        "^SAMPLE",
                        "!Sample_title",
                        "!Sample_characteristics",
                        "!Sample_relation",
                        "!Sample_source",
                        "!Sample_supplementary",
                        "!Sample_data_processing",
                    )
                )
            ]
            t = [x.split(" = ")[1] for x in s if "Sample_title" in x]
            print(i, t[:2], t[-1:], flush=True)
            Path(f"raw/GSE{i}_sample.txt").write_text("\n".join(s))
        time.sleep(0.4)
    except Exception as e:
        print(i, repr(e))
