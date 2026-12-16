import sys,requests,time,re,os,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Download a manageable European LDL GWAS or CAD GWAS in chunks and seek to chromosome 17. Rather than full file, query UCSC GWAS hub / REST if available for variant-level GWAS catalog data.
# Check UCSC public track hubs for GWAS summary stats
queries=[
 'https://api.genome.ucsc.edu/list/publicHubs',
 'https://api.genome.ucsc.edu/getData/track?genome=hg38&track=include&chrom=chr17&start=41866908&end=41930551'
]
for u in queries:
 try:
  r=requests.get(u,timeout=30); print(u,r.status_code,len(r.content),r.text[:500])
 except Exception as e: print(type(e).__name__,e)
