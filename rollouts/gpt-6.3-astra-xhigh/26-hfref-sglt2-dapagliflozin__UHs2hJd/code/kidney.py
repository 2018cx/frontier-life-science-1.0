import region as R
import re
from fetch import raw

j = "QTD000261"
R.link = lambda i: (
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000261/QTD000261.all.tsv.gz"
)
x = R.offsets(j)
print(x.keys(), flush=True)
a = x.get("16", x.get("chr16"))
m = a[(30900000 >> 14)]
n = a[(32100000 >> 14)] + 131072
print(m, n, n - m, flush=True)
h = R.byte(j, 0, 65535)[0]
print(h, flush=True)
if n - m < 80000000:
    b = R.byte(j, m, n)
    print(b[0], b[-1])
    out = [l for l in b if b"ENSG00000140675" in l]
    print(len(out), out[:1])
    (raw / "ciseqtl.tsv").write_bytes(b"\n".join([h] + out) + b"\n")
