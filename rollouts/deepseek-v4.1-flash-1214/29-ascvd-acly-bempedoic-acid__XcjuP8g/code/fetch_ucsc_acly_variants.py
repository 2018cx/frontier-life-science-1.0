import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Query UCSC genome browser REST for common SNPs in ACLY locus (raw variation records)
chrom='chr17'; start=41850000; end=41960000
u='https://api.genome.ucsc.edu/getData/track'
r=requests.get(u,params={'genome':'hg38','track':'snp151Common','chrom':chrom,'start':start,'end':end},timeout=60)
print(r.status_code,len(r.content),r.text[:300]); open('/app/data/raw/ucsc_snp151common_acly_locus.json','wb').write(r.content)
