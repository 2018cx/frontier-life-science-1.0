from fetch import *
import gzip, shutil

rows = []
for drug in ["Baricitinib", "Imatinib", "Tofacitinib"]:
    for path in sorted(raw.glob(drug + "_*.txt*")):
        if path.suffix == ".gz":
            continue
        member = path.name[len(drug) + 1 :]
        gz = path.with_suffix(".txt.gz")
        src = pr + drug + "_txt.zip#combined/txt/" + member
        with open(path, "rb") as f, gzip.open(gz, "wb", compresslevel=5) as out:
            shutil.copyfileobj(f, out)
        digest = hashlib.file_digest(open(path, "rb"), "sha256").hexdigest()
        with gzip.open(gz, "rb") as h:
            assert digest == hashlib.file_digest(h, "sha256").hexdigest()
        rows.append(f"{gz.name}\t{src}\t{path.stat().st_size}\t{digest}")
        path.unlink()
if rows:
    Path("mass_spec.tsv").write_text(
        "local\turl_and_member\tuncompressed_bytes\tuncompressed_sha256\n"
        + "\n".join(rows)
        + "\n"
    )
    print("\n".join(rows))
