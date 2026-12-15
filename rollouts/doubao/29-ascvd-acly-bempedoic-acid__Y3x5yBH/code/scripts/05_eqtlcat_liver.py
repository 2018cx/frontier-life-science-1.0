import pysam, time, gzip
url="https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000266/QTD000266.all.tsv.gz"
cols=["molecular_trait_id","chromosome","position","ref","alt","variant","ma_samples","maf","pvalue","beta","se","type","ac","an","r2","molecular_trait_object_id","gene_id","median_tpm","rsid"]
GENES={"ACLY":("ENSG00000131473",17,41866916,41930551),
       "HMGCR":("ENSG00000113161",5,75336329,75364241),
       "ALB":("ENSG00000163631",4,73397114,73426607)}
def fetch_retry(tbx, chrom, lo, hi, gid, tries=6):
    for t in range(tries):
        try:
            return [r for r in tbx.fetch(str(chrom), lo, hi) if r[16].split(".")[0]==gid]
        except Exception as e:
            print(f"  retry {t+1}: {e}"); time.sleep(3)
    raise RuntimeError("fetch failed")
tbx=pysam.TabixFile(url, parser=pysam.asTuple())
for sym,(gid,chrom,lo,hi) in GENES.items():
    rows=fetch_retry(tbx, chrom, lo-500000, hi+500000, gid)
    with gzip.open(f"data/eqtlcat_liver_{sym}.tsv.gz","wt") as out:
        out.write("\t".join(cols)+"\n")
        out.write("\n".join("\t".join(r) for r in rows)+"\n")
    top=sorted((float(r[8]),r[5],float(r[9]),float(r[10]),float(r[7]),r[18]) for r in rows)[:5]
    print(sym,"n=",len(rows))
    for x in top: print("   p=%.3g %s beta=%.3f se=%.3f maf=%.3f %s"%x)
