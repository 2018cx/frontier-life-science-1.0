from intervals import *
import hashlib


def getfile(s, part=2500000):
    rec = raw[s]
    dst = D / s
    if not dst.exists():
        chunks = parallel(lambda i: chunk(s, i, part), range(0, rec["size"], part), 10)
        with dst.open("wb") as f:
            for c in chunks:
                f.write(c)
    print(
        s,
        dst.stat().st_size,
        hashlib.md5(dst.read_bytes()).hexdigest() == rec["computed_md5"],
        flush=True,
    )


if __name__ == "__main__":
    for f in sys.argv[1:]:
        getfile(f)
