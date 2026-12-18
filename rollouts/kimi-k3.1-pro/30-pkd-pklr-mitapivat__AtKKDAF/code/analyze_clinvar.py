#!/usr/bin/env python3
from pathlib import Path
import gzip,csv,json,hashlib,re
from collections import Counter,defaultdict
import pandas as pd,numpy as np
ROOT=Path('/app');root=ROOT/'data/raw';out=ROOT/'analysis/tables';log=ROOT/'analysis/logs'
p=root/'clinvar/variant_summary.txt.gz'
expected_size=459755069
assert p.stat().st_size==expected_size
h=hashlib.sha256()
with p.open('rb') as f:
 for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
print('CLINVAR SHASUM',h.hexdigest(),'bytes',p.stat().st_size)
with gzip.open(p,'rt',encoding='utf-8') as f:
 reader=csv.DictReader(f,delimiter='\t')
 allrows=[r for r in reader if r['GeneSymbol']=='PKLR']
assert len(allrows)>100
(out/'clinvar_PKLR_records.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in allrows))
print('all rows',len(allrows),'unique variation IDs',len({r['VariationID'] for r in allrows}),'assemblies',Counter(r['Assembly'] for r in allrows))
# Deduplicate paired assembly records after extracting GRCh38 record; retain assembly NA in separate count.
unique={}
for r in allrows:
 if r['Assembly']=='GRCh38' and r['VariationID'] not in unique:unique[r['VariationID']]=r
 elif r['Assembly'] not in ['GRCh37','GRCh38'] and r['VariationID'] not in unique:unique[r['VariationID']]=r
print('unique records after assembly dedup',len(unique),'types',Counter(r['Type'] for r in unique.values()))
print('classifications',Counter(r['ClinicalSignificance'] for r in unique.values()))
print('clinical germline disease explicitly present count',sum('Deficiency of pyruvate kinase' in r['PhenotypeList'] for r in unique.values()))
print('PKLR-related disorder explicitly present count',sum('PKLR-related disorder' in r['PhenotypeList'] for r in unique.values()))
print('genotypes other than germline',Counter(r['OriginSimple'] for r in unique.values()))
# Curated submission support is a phenotype-linked genetic record, not primary functional evidence.
for r in unique.values():
 r['group']='P_LP' if r['ClinicalSignificance'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'] else ('B_LB' if r['ClinicalSignificance'] in ['Benign','Likely benign','Benign/Likely benign'] else r['ClinicalSignificance'])
print('grouped',Counter(r['group'] for r in unique.values()))
# Exact GRCh38 coordinate and REF/ALT identity for the allele join.
v4=json.loads((root/'gnomad/PKLR_gnomad_r4.json').read_text())['data']['gene']['variants']
gn={x['variant_id']:x for x in v4}
joined=[];unmatched=[]
for id,r in unique.items():
 vid=f"{r['Chromosome']}-{r['PositionVCF']}-{r['ReferenceAlleleVCF']}-{r['AlternateAlleleVCF']}"
 x=gn.get(vid)
 if x:
  seq=x.get('exome') or x.get('genome') or x.get('joint')
  new={'VariationID':id,'Name':r['Name'],'Type':r['Type'],'Class':r['ClinicalSignificance'],'group':r['group'],'variant_id':vid,'AC':seq['ac'],'AN':seq['an'],'AF':seq['af'],'homozygotes':seq['homozygote_count'],'hgvsp':x['hgvsp'],'consequence':x['consequence'],'source':'exome' if x.get('exome') else ('genome' if x.get('genome') else 'joint'),'origin':r['OriginSimple'],'PhenotypeList':r['PhenotypeList'],'reviewStatus':r['ReviewStatus'],'LastEvaluated':r['LastEvaluated'],'Submitters':r['NumberSubmitters'],'guidelines':r['Guidelines']}
  joined.append(new)
 else:unmatched.append({**r,'gnomad_variant_id':vid})
print('exact joined',len(joined),'unmatched',len(unmatched),'join keys unique',len({x['variant_id'] for x in joined}))
joined=pd.DataFrame(joined);joined.to_csv(out/'clinvar_gnomad_PKLR_exact_GRCh38_join.tsv',sep='\t',index=False)
pd.DataFrame(unmatched).to_json(out/'clinvar_gnomad_unmatched.json',orient='records',indent=1)
for g in ['P_LP','Conflicting classifications of pathogenicity','Uncertain significance','B_LB']:
 s=joined[joined['group']==g]
 print('ALIKE',g,'total_n',len(s),'with_gnomAD',len(s),'AC>0',sum(s.AC>0),'AF median',s.AF.median(),'homozygotes_total',s.homozygotes.sum(),'maxAF',s.AF.max())
 print(s[['Name','Class','variant_id','AC','AN','AF','homozygotes','consequence','reviewStatus']].to_string(index=False))
print('OTHER significant groups',Counter(r['group'] for r in unique.values()))
for _,r in joined[joined['group']=='P_LP'].sort_values('AF',ascending=False).head(15).iterrows():print('P_FREQUENCY',r.Name,r.variant_id,r.AC,r.AN,r.AF,r.homozygotes,r['Class'],r.reviewStatus)
# Controls: common pathogenic versus benign-submitted alleles; frequencies do not prove benignity or causality.
for g in ['P_LP','B_LB','Uncertain significance','Conflicting classifications of pathogenicity']:
 s=joined[joined['group']==g]
 print('FREQ',g,'n',len(s),'median_AF',float(s.AF.median()),'q90',float(s.AF.quantile(.9)));
# Main pathogenic/plausibly relevant alleles for structure + population; selection comes from joined rows, not recollection.
for name in ['p.Arg486Trp','p.Arg510Gln','p.Arg479His','p.Arg532Trp','p.Glu241Ter','p.Arg41Trp','p.Asp331Glu']:
 print('KEY ALLELES')
 for r in allrows:
  if name in r['Name']:print({k:r.get(k) for k in ['VariationID','Name','ClinicalSignificance','Assembly','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF','OriginSimple','PhenotypeList','ReviewStatus','LastEvaluated']})
# Human-readable concise condensed table of alleles with non-conflicting P or LP and RK phenotype.
pd.DataFrame(unique.values()).to_csv(out/'clinvar_PKLR_assembly_na_deduplicated.tsv',sep='\t',index=False)
with (log/'clinvar_analysis.json').open('w') as f:json.dump({'sha256':h.hexdigest(),'size':p.stat().st_size,'raw_rows':len(allrows),'unique_variation_ids':len(unique),'gnomad_exact_joins':len(joined),'groups':Counter(r['group'] for r in unique.values())},f,indent=2,default=str)
