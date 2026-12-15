import pysam, gzip, json
URLS={
 "I9_CORATHER":"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_CORATHER.gz",
 "I9_CHD":"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_CHD.gz",
}
REGIONS={"ACLY":("17",41_866_916-500_000,41_930_551+500_000),
         "HMGCR":("5",75_336_329-500_000,75_364_241+500_000),
         "ALB":("4",73_397_114-500_000,73_426_607+500_000)}
for tag,url in URLS.items():
    tbx=pysam.TabixFile(url, parser=pysam.asTuple(), encoding="utf-8")
    hdr=tbx.header[-1].split("\t")
    print(tag,"header:",hdr)
    n=0
    with gzip.open(f"data/finngen_R12_{tag}_regions.tsv.gz","wt") as out:
        out.write("\t".join(hdr)+"\n")
        for gene,(chrom,lo,hi) in REGIONS.items():
            for row in tbx.fetch(chrom,lo,hi):
                out.write("\t".join(row)+"\n"); n+=1
    print(tag,"rows written:",n)
