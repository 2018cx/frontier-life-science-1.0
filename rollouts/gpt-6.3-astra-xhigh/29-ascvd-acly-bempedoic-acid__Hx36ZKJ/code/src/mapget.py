from get import *

url = (
    "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-53847/map/emd_53847.map.gz"
)
size = 417499837
span = 10000000
p = R / "mapchunks"
p.mkdir(exist_ok=True)


def chunk(i):
    f = p / str(i)
    m = min(size, i + span)
    b = get(url, f, (i, m - 1))
    assert len(b) == m - i
    print(i, len(b), flush=True)


if __name__ == "__main__":
    jobs(chunk, range(0, size, span), 4)
    if all((p / str(i)).exists() for i in range(0, size, span)):
        with open(R / "emd_53847.map.gz", "wb") as o:
            for i in range(0, size, span):
                o.write((p / str(i)).read_bytes())
