from get import *

base = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/"


def eq(x):
    t = "QTD%06d" % x
    file = R / (t + ".txt.gz")
    if not file.exists():
        file.write_bytes(
            gzip.compress(
                b"\n".join(
                    tbi(base + t + "/" + t + ".all.tsv.gz", t, 17, 41598000, 42198000)
                )
                + b"\n"
            )
        )


get(
    "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv",
    R / "r7.tsv",
)
jobs(eq, [266, 136, 131, 116, 356, 281], 3)
