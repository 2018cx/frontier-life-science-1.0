import pysam, gzip, time
url="https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz"
HDR="rsID\tCHROM\tPOS_b37\tREF\tALT\tN\tN_studies\tPOOLED_ALT_AF\tEFFECT_SIZE\tSE\tpvalue_neg_log10\tpvalue\tpvalue_neg_log10_GC\tpvalue_GC"
REGIONS={"ACLY":("17",40023161,40086795),
         "HMGCR":("5",74632154,74657929),
         "ALB":("4",74262831,74287129)}
def retry(tbx,chrom,lo,hi,tries=6):
    for t in range(tries):
        try: return [list(r) for r in tbx.fetch(chrom,lo,hi)]
        except Exception as e: print("retry",e); time.sleep(3)
    raise RuntimeError
tbx=pysam.TabixFile(url, parser=pysam.asTuple())
for sym,(chrom,lo,hi) in REGIONS.items():
    rows=retry(tbx,chrom,lo-500000,hi+500000)
    with gzip.open(f"data/glgc_ldl_{sym}.tsv.gz","wt") as out:
        out.write(HDR+"\n"); out.write("\n".join("\t".join(r) for r in rows)+"\n")
    top=sorted(rows,key=lambda r:float(r[11]))[:3]
    print(sym,"n=",len(rows))
    for r in top: print("   p=%.3g %s:%s %s>%s beta=%.4f se=%.4f af=%.3f N=%s"%(float(r[11]),r[1],r[2],r[3],r[4],float(r[8]),float(r[9]),float(r[7]),r[5]))
