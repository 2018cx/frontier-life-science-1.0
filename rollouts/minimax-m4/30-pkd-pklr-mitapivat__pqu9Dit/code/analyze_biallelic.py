#!/usr/bin/env python3
import json,re,collections
R=json.load(open('/app/data/raw/clinvar_pkLR_submissions.json'))
def contexts(pat):
 out=[]
 for r in R:
  txt=r['Description']
  # split into sentences
  for s in re.split(r'(?<=[.!?])\s+',txt):
   if re.search(pat,s,re.I):
    # exclude population-database-only observations
    if re.search(r'gnomAD|ExAC|population database|control chromosomes|reference population',s,re.I) and not re.search(r'patient|individual|affected|family|proband|case',s,re.I):
     continue
    out.append((r,s))
 return out
for label,pat in [('homozygous',r'homozyg'),('compound',r'compound\s+heterozyg'),('in_trans',r'\bin\s+trans\b')]:
 H=contexts(pat); print('\n',label,'records',len(H),'unique SCV',len(set(r['SCV'] for r,s in H)),'unique variation',len(set(r['VariationID'] for r,s in H)),'submitters',len(set(r['Submitter'] for r,s in H)))
 print('disease phenotype',sum('Deficiency of pyruvate kinase' in r['ReportedPhenotypeInfo'] for r,s in H),'unique variation',len(set(r['VariationID'] for r,s in H if 'Deficiency of pyruvate kinase' in r['ReportedPhenotypeInfo'])))
 for r,s in H[:40]: print(r['VariationID'],r['SCV'],r['Submitter'],'|',s[:500])
