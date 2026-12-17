from get import *
import re

series = [
    247358,
    232837,
    298817,
    106347,
    298582,
    298085,
    298082,
    297526,
    240439,
    206846,
    148628,
    148627,
    147770,
    310332,
    307420,
    253091,
    233081,
    233080,
    240424,
    240409,
    240406,
    201844,
    191059,
]


def info(x):
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE%snnn/GSE%s/" % (x // 1000, x)
    b = get(base + "matrix/").decode()
    links = re.findall('href="(GSE.+?txt.gz)"', b)
    samp = []
    for link in links[:1]:
        with requests.get(base + "matrix/" + link, stream=True) as a:
            buf = (
                zlib.decompressobj(31)
                .decompress(next(a.iter_content(65536)))
                .decode(errors="ignore")
            )
            samp = [
                l
                for l in buf.splitlines()
                if l.startswith(
                    (
                        "!Sample_title",
                        "!Sample_organism",
                        "!Sample_characteristics",
                        "!Sample_source_name",
                        "!Sample_geo_accession",
                        "!Sample_supplementary_file",
                    )
                )
            ]
            (R / (str(x) + ".samples")).write_text("\n".join(samp))
    b = get(base + "suppl/").decode()
    links = re.findall('href="(GSE.+?)"', b)
    print(
        x,
        links[:4],
        [
            (l.split("\t")[1:4], l.split("\t")[-1])
            for l in samp
            if l.startswith(("!Sample_title", "!Sample_organism"))
        ],
        flush=True,
    )


if __name__ == "__main__":
    jobs(info, series, 4)
