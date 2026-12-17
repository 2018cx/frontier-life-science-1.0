from download import *

ids = [
    298082,
    298081,
    322780,
    324019,
    316533,
    316531,
    221447,
    306237,
    227290,
    262149,
    228155,
    319229,
    282870,
    305254,
    240121,
    162739,
    54394,
]


def look(i):
    try:
        u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{i}&targ=all&form=text&view=brief"
        r = requests.get(u, timeout=40)
        ls = [
            l
            for l in r.text.splitlines()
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
        Path(f"raw/GSE{i}_screen.txt").write_text("\n".join(ls))
        t = [x.split(" = ")[1] for x in ls if x.startswith("!Sample_title")]
        f = [x.split("/")[-1] for x in ls if x.startswith("!Series_supplementary")]
        print(i, len(t), t[:2], t[-1:], f[:3], flush=True)
    except Exception as e:
        print(i, e)


with cf.ThreadPoolExecutor(2) as t:
    list(t.map(look, ids))
