import json,math
x=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
# GTEx eQTL significance threshold commonly 0.05/Ntests; get total tests from GTEx API dataset info? Print aggregate across any tissue
from collections import defaultdict
by=defaultdict(list)
for r in x: by[r['tissueSiteDetailId']].append(r)
print('tissues with any ACLY eQTL',len(by),'total records',len(x),'min p',min(r['pValue'] for r in x))
# Bonferroni per tissue approximate N gene-variant pairs: GTEx v8 study has 49 tissues and ~1.5e10 tests? use portal's displayed p only.
# Directly identify what fraction p<5e-8, 1e-6, 1e-4
for th in [5e-8,1e-6,1e-5,1e-4,1e-3]: print(th,sum(r['pValue']<th for r in x))
# Count top tissue signal per tissue with p < 5e-8
print('tissues strong',[(t,len([r for r in a if r['pValue']<1e-6]),min(r['pValue'] for r in a)) for t,a in by.items() if min(r['pValue'] for r in a)<1e-5])
