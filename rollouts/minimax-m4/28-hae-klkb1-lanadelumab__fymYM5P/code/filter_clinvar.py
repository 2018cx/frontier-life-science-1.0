import gzip,csv,sys,collections
src='/app/analysis/data_raw/clinvar_20261208.vcf.gz'
out='/app/analysis/tables/clinvar_hae_genes.tsv'
genes={'KLKB1','SERPING1','F12','PLG','KNG1','ANGPT1','MYOF','HS3ST6'}
fields=['CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO']
n=0
with gzip.open(src,'rt') as f, open(out,'w',newline='') as o:
    w=csv.writer(o,delimiter='\t'); w.writerow(fields+['matched_genes'])
    for line in f:
        if line.startswith('#'): continue
        p=line.rstrip('\n').split('\t')
        info=p[7]
        geneinfo=''
        for x in info.split(';'):
            if x.startswith('GENEINFO='): geneinfo=x[9:]; break
        symbols=[x.split(':')[0] for x in geneinfo.split('|') if x]
        m=sorted(set(symbols)&genes)
        if m:
            w.writerow(p[:8]+['|'.join(m)]); n+=1
print('selected',n)
