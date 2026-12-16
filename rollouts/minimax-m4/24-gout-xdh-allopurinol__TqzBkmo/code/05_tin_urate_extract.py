"""Stream the Tin et al. 2019 trans-ancestral serum-urate summary statistics (GRCh37)."""
import gzip, sys, os
OUT = '/app/analysis/tables'
SRC = '/app/data/raw/tin2019_urate_all741.txt.gz'
region = open(f'{OUT}/tin2019_urate_XDH_region_hg19.tsv', 'w')
gwsig = open(f'{OUT}/tin2019_urate_genomewide_sig.tsv', 'w')
n = 0; n_region = 0; n_sig = 0
first = True
with gzip.open(SRC, 'rt') as f:
    for line in f:
        if first:
            first = False
            hdr = line.rstrip('\n')
            print('HEADER:', repr(hdr), flush=True)
            region.write(hdr + '\n'); gwsig.write(hdr + '\n')
            continue
        n += 1
        flds = line.rstrip('\n').split('\t')
        if len(flds) < 9:
            continue
        try:
            chrom = flds[0].replace('chr', '')
            pos = int(flds[1])
            p = float(flds[8])
        except ValueError:
            continue
        if chrom == '2' and 31400000 <= pos <= 31700000:
            region.write(line); n_region += 1
        if p < 5e-8:
            gwsig.write(line); n_sig += 1
        if n % 2000000 == 0:
            print(f'  {n} variants, region {n_region}, gwsig {n_sig}', flush=True)
region.close(); gwsig.close()
print(f'TOTAL variants {n}; region rows {n_region}; genome-wide significant {n_sig}', flush=True)
