"""Run from /app. Exact successful source URLs are in logs/urls.tsv. Set --fetch for fresh data."""

from fetch import *
import subprocess, shutil

raw.mkdir(parents=True, exist_ok=True)
root = pathlib.Path("/app/analysis")
logs = root / "logs"
if "--fetch" in sys.argv:
    jobs = {}
    for entry in (logs / "urls.tsv").read_text().splitlines():
        name, url, length = entry.split("\t")
        if name.endswith(".bgz") or name.startswith(
            (
                "count",
                "h116counts",
                "m5406",
                "m573",
                "m462",
                "m120",
                "ct_",
                "finngen",
                "hpa",
                "NCT03074630",
                "NCT03087773",
                "NCT03152552",
                "NCT03226457",
                "NCT03030222",
                "NCT05346653",
                "NCT03338855",
                "gwas.index",
                "nct.json",
                "datacite",
                "gtex8",
                "gtex_index",
                "sra.recount",
                "sra.gene",
                "eqtlweb",
            )
        ):
            continue
        jobs[name] = url
    batch([(n, url) for n, url in jobs.items() if not n.startswith("cv")], 4)
    for n, url in jobs.items():
        if n.startswith("cv"):
            print(get((n, url)))
            time.sleep(0.38)
    subprocess.run(
        [
            sys.executable,
            str(root / "locate.py"),
            "Heart failure with reduced ejection fraction",
            "Left ventricular ejection fraction",
            "Heart failure with preserved ejection fraction",
        ],
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(root / "region.py"),
            "GCST90654628",
            "GCST90668010",
            "GCST90654629",
            "GCST90797572",
        ],
        check=True,
    )
    subprocess.run([sys.executable, str(root / "kidney.py")], check=True)
for key, cmd in [
    ("structure", "structure"),
    ("density", "mapfit"),
    ("halves", "halves"),
    ("states", "state"),
    ("paralog", "paralog"),
    ("tissue", "tissue"),
    ("heart", "heart"),
    ("splicing", "splicing junctions"),
    ("exons", "splicing exons"),
    ("genetics", "genetics"),
    ("trials", "trials"),
    ("plots", "plots"),
]:
    name, *args = cmd.split()
    print("Running", name, *args, flush=True)
    with (logs / (key + ".txt")).open("w") as f:
        subprocess.run(
            [sys.executable, str(root / (name + ".py")), *args],
            stdout=f,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
            check=True,
        )
