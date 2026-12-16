import os, sys
os.environ["HTTPS_PROXY"]="http://127.0.0.1:8900"
os.environ["HTTP_PROXY"]="http://127.0.0.1:8900"
os.environ["https_proxy"]="http://127.0.0.1:8900"
os.environ["http_proxy"]="http://127.0.0.1:8900"
import pysam, json, time

BASES = {
 "GCST90475983":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475983/harmonised/GCST90475983.h.tsv.gz",
 "GCST90654628":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654628/harmonised/GCST90654628.h.tsv.gz",
 "GCST009541":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/harmonised/31919418-GCST009541-EFO_0003144.h.tsv.gz",
}
def fetch(acc, region, out):
    url = BASES[acc]
    t=time.time()
    tb = pysam.TabixFile(url, threads=4)
    rows=[]
    for row in tb.fetch(region):
        rows.append(row)
    hdr = tb.header[-1] if tb.header else ""
    tb.close()
    open(out,"w").write(hdr+"\n"+"\n".join(rows)+"\n")
    print(f"{acc} {region}: {len(rows)} rows in {time.time()-t:.1f}s -> {out}")
    return rows, hdr

if __name__=="__main__":
    acc = sys.argv[1]; region = sys.argv[2]; out = sys.argv[3]
    rows, hdr = fetch(acc, region, out)
    print("header:", hdr)
    for r in rows[:3]: print("   ", r)
