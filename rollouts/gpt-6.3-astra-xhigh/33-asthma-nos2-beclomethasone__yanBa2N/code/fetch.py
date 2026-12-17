from geo import *

files = [
    "GSE201955_RNAseq_118_processeddata.txt.gz",
    "GSE280802_RAW.tar",
    "GSE264325_P337_BE_counts_norm.csv.gz",
    "GSE301357_Raw_counts_B_BR_Pl.txt.gz",
    "GSE92742_Broad_LINCS_pert_info.txt.gz",
    "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz",
    "GSE329569_read_counts.txt.gz",
]


def fetch(n):
    g = n.split("_")[0].split(".")[0].split("-")[0]
    d = "matrix" if "_series_matrix" in n else "suppl"
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/{d}/{n}"
    if g.startswith("GPL"):
        u = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3]}nnn/{g}/annot/{n}"
    try:
        f = download((u, None))
        print(n, f.stat().st_size, flush=True)
        if d == "matrix":
            inspect(f)
    except Exception as e:
        print(e, flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(2) as pool:
        list(
            pool.map(
                fetch,
                (
                    (
                        [
                            g + "_series_matrix.txt.gz"
                            for g in "GSE201955-GPL16791 GSE201955-GPL20301 GSE280802 GSE264325 GSE206510 GSE301357 GSE84906".split()
                        ]
                        + files
                        + ["GPL6104.annot.gz"]
                    )
                    if len(sys.argv) == 1
                    else sys.argv[1:]
                ),
            )
        )
