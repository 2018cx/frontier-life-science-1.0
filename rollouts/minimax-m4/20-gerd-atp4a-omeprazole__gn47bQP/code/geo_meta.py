import sys, re; sys.path.insert(0,"/app/analysis")
from fetch import get
def soft(acc, targ="self"):
    u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"
    r = get(u, timeout=120)
    return r.text
for acc in sys.argv[1:]:
    t = soft(acc)
    print("="*100); print(acc)
    keep = [l for l in t.split("\n") if re.match(r"^(!Series_title|!Series_summary|!Series_overall_design|!Series_type|!Series_sample_id|!Series_supplementary_file)", l)]
    for l in keep[:40]:
        print("  ", l[:400])
