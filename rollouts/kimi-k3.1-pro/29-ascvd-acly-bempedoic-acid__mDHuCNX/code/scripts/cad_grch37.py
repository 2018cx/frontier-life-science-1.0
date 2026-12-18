from pathlib import Path
import pandas as pd
root=Path('/app/analysis')
cols=['marker','chr','pos','ea','oa','beta','se','p','n','af','rsid','info','z']
cad=pd.read_csv(root/'data/cad/CAD_UKBIOBANK_ACLY_2Mb.tsv',sep=r'\s+',names=cols)
span=(40023161,40086795)
all_local=cad[cad.pos.between(span[0]-1000000,span[1]+1000000)].sort_values(['pos','marker'])
print('all retrieved variants',len(all_local),'raw minimum p',all_local.p.min())
out=all_local[all_local["info"] >= 0.8].copy()
print('INFO>=0.8 retained rows',len(out))
out.to_csv(root/'data/cad/CAD_UKBIOBANK_ACLY_GRCh37_2Mb.tsv',sep='\t',index=False)
for label,d in [('GRCh37 exact ACLY+/-1Mb',out),('GRCh37 exact ACLY gene body',out[out.pos.between(*span)])]:
 print(label,len(d))
 if len(d):
  print(d.loc[d.p.idxmin()].to_dict(), 'minP*variants',min(1,d.p.min()*len(d)))
print('WARNING: initial coordinates wrongly reused GRCh38 values. This exact-build query is definitive, and wrong-build numbers are excluded.')
print('Lead-distance from ACLY end',out.loc[out.p.idxmin(),'pos']-span[1])
