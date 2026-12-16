import sys; sys.path.insert(0,"/app/analysis")
from fetch import get
import pysam, os

BASE = "https://storage.googleapis.com/finngen-public-data-r10/summary_stats/"
# GRCh38 windows (Ensembl): ATP4A chr19:35,549,339-35,563,658 ; ATP4B chr13:113,648,804-113,658,198
REGIONS = {"ATP4A": ("19", 35_450_000, 35_700_000), "ATP4B": ("13", 113_550_000, 113_800_000)}

def fetch_region(trait, chrom, start, end, cache_dir="fg"):
    os.makedirs(cache_dir, exist_ok=True)
    url = BASE + f"finngen_R10_{trait}.gz"
    tbx_path = os.path.join(cache_dir, f"finngen_R10_{trait}.gz.tbi")
    if not os.path.exists(tbx_path):
        r = get(url + ".tbi", timeout=120)
        r.raise_for_status()
        open(tbx_path,"wb").write(r.content)
    tbx = pysam.TabixFile(url, index=tbx_path)
    rows = []
    for row in tbx.fetch(chrom, start, end):
        rows.append(row.split("\t"))
    return tbx.header[0] if tbx.header else None, rows

if __name__ == "__main__":
    traits = sys.argv[1:] or ["K11_REFLUX"]
    for trait in traits:
        for g,(c,s,e) in REGIONS.items():
            try:
                hdr, rows = fetch_region(trait, c, s, e)
                cols = hdr.lstrip("#").split("\t") if hdr else []
                print(f"== {trait} {g} {c}:{s}-{e}  n={len(rows)}")
                if rows and not cols:
                    cols = [f"c{i}" for i in range(len(rows[0]))]
                # column indices
                ix = {k:i for i,k in enumerate(cols)}
                pi = ix.get("pval", 7)
                best = sorted(rows, key=lambda r: float(r[pi]))[:5]
                print("   cols:", cols[:14])
                for b in best:
                    print("   ", b[0], b[1], b[2], b[3], b[4], "p=%.3g"%float(b[pi]),
                          "beta=%s"%b[ix["beta"]] if "beta" in ix else "",
                          "se=%s"%b[ix["se"]] if "se" in ix else "",
                          "af_cases=%s"%b[ix["af_alt_cases"]] if "af_alt_cases" in ix else "",
                          "nearest=%s"%b[ix["nearest_genes"]] if "nearest_genes" in ix else "")
            except Exception as ex:
                print("ERR", trait, g, type(ex).__name__, str(ex)[:200])
