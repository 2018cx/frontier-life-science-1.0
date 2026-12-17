from download import *
import csv

p = Path("raw/sh_manifest.json")
if not p.exists():
    p.write_text(
        json.dumps(
            requests.get("https://api.figshare.com/v2/articles/6025238").json()[
                "files"
            ],
            indent=2,
        )
    )
files = json.loads(p.read_text())
base = [
    (x["name"], x["download_url"], x["computed_md5"])
    for x in files
    if x["id"] in (11489717, 11489723, 11489708, 11489711)
]


def header(x):
    if "lfc" not in x["name"].lower():
        return
    r = requests.get(x["download_url"], headers={"Range": "bytes=0-46000"}, timeout=60)
    a = r.content.decode(errors="ignore").splitlines()
    print(
        x["name"],
        r.status_code,
        a[0][:72],
        a[1][:64],
        [
            s
            for s in a[0].split(",")
            if any(
                n in s.upper()
                for n in [
                    "MESO",
                    "H2052",
                    "H2452",
                    "H28_",
                    "MSTO",
                    "PLEURA",
                    "MET5A",
                    "MES1",
                    "MES2",
                    "H226",
                    "HMMME",
                ]
            )
        ],
        flush=True,
    )
    Path("raw/" + x["name"] + ".header").write_text(a[0])


with cf.ThreadPoolExecutor(5) as t:
    list(t.map(header, files))
run(base)
