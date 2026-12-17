import glob, gzip, sys, os, csv
from collections import Counter

for f in sorted(glob.glob("/app/data/raw/GSE*.gz*")):
    if sys.argv[1:] and not any(x in f for x in sys.argv[1:]):
        continue
    print(os.path.basename(f))
    try:
        for row in csv.reader(gzip.open(f, "rt", errors="replace"), delimiter="\t"):
            if not row:
                continue
            if not row[0].startswith("!"):
                break
            k = row[0]
            if k in (
                "!Sample_title",
                "!Sample_characteristics_ch1",
                "!Sample_platform_id",
                "!Series_supplementary_file",
                "!Sample_source_name_ch1",
            ):
                print(k, len(row) - 1, str(Counter(row[1:]).most_common(10))[:300])
    except EOFError:
        pass
