from geo import *


def meta(g):
    def one(g):
        return get(
            f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=quick"
        ).text.splitlines()

    rows = one(g)
    gsm = [l.split(" = ")[-1] for l in rows if l.startswith("!Series_sample_id")]
    supp = [
        l.split("/")[-1] for l in rows if l.startswith("!Series_supplementary_file")
    ]
    if not gsm:
        print(g, "no samples")
        return
    rows = one(gsm[0])
    print(
        g,
        len(gsm),
        supp[:10],
        gsm[0],
        [
            l.split(" = ")[-1][:140]
            for l in rows
            if re.match(
                "!Sample_(source_name|characteristics|platform_id|title|supplementary_file|treatment_protocol)",
                l,
            )
        ],
        flush=True,
    )


if __name__ == "__main__":
    for g in sys.argv[1:]:
        try:
            meta(g)
        except Exception as e:
            print(e)
