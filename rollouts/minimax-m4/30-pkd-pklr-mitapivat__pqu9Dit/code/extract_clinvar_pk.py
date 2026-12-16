#!/usr/bin/env python3
"""Extract all PKLR records from the dated ClinVar GRCh38 VCF."""
import gzip, json, sys
src=sys.argv[1]; out=sys.argv[2]
rows=[]; n=0
with gzip.open(src,'rt') as f:
    for line in f:
        if line.startswith('#'): continue
        n+=1
        if 'PKLR:5313' not in line: continue
        chrom,pos,vid,ref,alt,qual,flt,info=line.rstrip('\n').split('\t')[:8]
        d={'CHROM':chrom,'POS':int(pos),'ID':vid,'REF':ref,'ALT':alt,'QUAL':qual,'FILTER':flt}
        for item in info.split(';'):
            if '=' in item:
                k,v=item.split('=',1); d[k]=v
            else: d[item]=True
        rows.append(d)
with open(out,'w') as f: json.dump(rows,f,indent=1)
print('scanned',n,'pkLR_rows',len(rows))
from collections import Counter
print('CLNSIG',Counter(r.get('CLNSIG') for r in rows).most_common())
print('CLNDN',Counter(r.get('CLNDN') for r in rows).most_common(20))
print('MC',Counter(r.get('MC') for r in rows).most_common(20))
print('CLNVC',Counter(r.get('CLNVC') for r in rows).most_common())
