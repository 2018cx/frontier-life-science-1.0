import pysam, pandas as pd
url="https://finngen-public-data-r10.storage.googleapis.com/summary_stats/finngen_R10_J10_ASTHMA_MAIN_EXMORE.gz"
tb=pysam.TabixFile(url, index="/app/data/raw/finngen/asthmain_exmore.tbi")
hdr=tb.header[0].lstrip('#').split('\t')
regions={'ADRB2':('5',148826611,148828623),'ADRB1':('10',114043866,114046904)}
allrows=[]
for gene,(chrom,lo,hi) in regions.items():
    rows=[dict(zip(hdr,r.split('\t')), locus=gene) for r in tb.fetch(chrom,lo-1,hi)]
    allrows+=rows
df=pd.DataFrame(allrows)
for c in ['pos','pval','beta','sebeta','af_alt']:
    df[c]=pd.to_numeric(df[c], errors='coerce')
df.to_csv('/app/analysis/tables/finngen_adrb_loci.csv', index=False)
print('variants retrieved:', len(df))
for gene in regions:
    sub=df[df.locus==gene]
    print(f'\n== {gene}: {len(sub)} variants; min p = {sub.pval.min():.3g} ==')
    print(sub.nsmallest(8,'pval')[['chrom','pos','rsids','nearest_genes','ref','alt','beta','pval','af_alt']].to_string(index=False))
for rs in ['rs1042713','rs1042714','rs1800888']:
    h=df[df.rsids.str.contains(rs, na=False)]
    print('\n', rs)
    print(h[['locus','chrom','pos','ref','alt','beta','sebeta','pval','af_alt']].to_string(index=False))
# 100 kb window around ADRB2 for regional context
w=[dict(zip(hdr,r.split('\t'))) for r in tb.fetch('5',148826611-100000,148828623+100000)]
w=pd.DataFrame(w); w['pval']=pd.to_numeric(w.pval)
print('\nADRB2 +-100kb: variants', len(w), 'min p', w.pval.min())
print(w.nsmallest(6,'pval')[['pos','rsids','nearest_genes','pval','beta']].to_string(index=False))
