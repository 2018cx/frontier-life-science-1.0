#!/usr/bin/env python3
import gzip,csv,json,re,sys,collections,os
src='/app/data/raw/clinvar_submission_summary.txt.gz'; out='/app/data/raw/clinvar_pkLR_submissions.json'
cols=['VariationID','ClinicalSignificance','DateLastEvaluated','Description','SubmittedPhenotypeInfo','ReportedPhenotypeInfo','ReviewStatus','CollectionMethod','OriginCounts','Submitter','SCV','SubmittedGeneSymbol','ExplanationOfInterpretation','SomaticClinicalImpact','Oncogenicity']
rows=[]; n=0
with gzip.open(src,'rt',errors='replace') as f:
 for line in f:
  if line.startswith('#'): continue
  x=line.rstrip('\n').split('\t')
  if len(x)<12: continue
  if x[11] != 'PKLR': continue
  n+=1
  d={c:(x[i] if i<len(x) else '') for i,c in enumerate(cols)}
  rows.append(d)
json.dump(rows,open(out,'w'),indent=1)
print('PKLR submissions',n)
print('class',collections.Counter(r['ClinicalSignificance'] for r in rows).most_common())
print('review',collections.Counter(r['ReviewStatus'] for r in rows).most_common())
print('collection',collections.Counter(r['CollectionMethod'] for r in rows).most_common())
print('phenotype',collections.Counter(r['ReportedPhenotypeInfo'] for r in rows).most_common(20))
print('origin',collections.Counter(r['OriginCounts'] for r in rows).most_common(20))
for pat in ['homozyg','compound','biallel','two variant','trans','segregat','heterozyg']:
 hits=[r for r in rows if re.search(pat,r['Description']+' '+r['SubmittedPhenotypeInfo']+' '+r['ReportedPhenotypeInfo'],re.I)]
 print('PAT',pat,len(hits),'unique variation',len(set(r['VariationID'] for r in hits)))
 for r in hits[:15]: print(' ',r['VariationID'],r['ClinicalSignificance'],r['SCV'],r['Submitter'],r['Description'][:500].replace('\n',' '))
