from fetch import *
import glob, json

st = {
    a["accession_id"]: a for f in raw.glob("search_*.json") for a in json.load(open(f))
}


def link(i):
    return (
        st[i]["full_summary_stats"].replace("http:", "https:")
        + "/harmonised/"
        + i
        + ".h.tsv.gz"
    )


if __name__ == "__main__":
    batch(
        [
            (i + ext, link(i) + ext)
            for i in sys.argv[1:]
            for ext in [".tbi", "-meta.yaml"]
        ]
    )
