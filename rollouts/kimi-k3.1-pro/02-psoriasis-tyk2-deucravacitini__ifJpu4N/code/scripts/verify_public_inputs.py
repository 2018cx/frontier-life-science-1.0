import pysam, math, csv
from collections import Counter
base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
for endpoint in ['L12_PSORIASIS','L12_PSORI_VULG','M13_PSORIARTH']:
    with pysam.TabixFile(base+'finngen_R12_'+endpoint+'.gz',parser=pysam.asTuple()) as table:
        matches=[row for row in table.fetch('19',10352441,10352443) if row[1]=='10352442' and row[4]=='rs34536443']
        assert len(matches)==1,(endpoint,len(matches))
        row=matches[0]
        b,se=map(float,(row[8],row[9]))
        print(endpoint,' '.join(row))
        print('derived',endpoint,'OR',math.exp(b),'CI',math.exp(b-1.96*se),math.exp(b+1.96*se),'z',b/se)
with open('/app/analysis/tables/finngen_TYK2_region_500kb.tsv') as f:
    lines=[line.rstrip('\n').split('\t') for line in f]
print('regional_variants',len(lines))
sig=[r for r in lines if float(r[6])<5e-8]
print('significant_n',len(sig),'nearest_genes',Counter(r[5] for r in sig))
print('significant_variants',[(r[4],r[5],r[6]) for r in sig])
