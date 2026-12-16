import gzip,csv,math
spec=[('GCST90083031','urate','/app/data/raw/GCST90083031_burden.tsv.gz'),('GCST90081863','gout_selfreport','/app/data/raw/GCST90081863_burden.tsv.gz'),('GCST90084382','gout_icd10','/app/data/raw/GCST90084382_burden.tsv.gz')]
keep=['M1.1','M1.01','M1.001','M1.0001','M3.1','M3.01','M3.001','M3.0001']
rows=[]
for acc,trait,path in spec:
 r=csv.DictReader(gzip.open(path,'rt'),delimiter='\t')
 for x in r:
  if x['Name'].startswith('XDH('):
   model=x['effect_allele']
   if model in keep:
    rows.append(dict(study=acc,trait=trait,variant_class=model,effect=float(x.get('beta') or math.log(float(x['odds_ratio']))),lo=float(x.get('ci_lower') or math.log(float(x['ci_lower']))),hi=float(x.get('ci_upper') or math.log(float(x['ci_upper']))),p=float(x['p_value']),eaf=float(x['effect_allele_frequency'])))
import pandas as pd
d=pd.DataFrame(rows);d['measure']=['logOR' if 'gout' in t else 'beta_SD' for t in d.trait]
d.to_csv('/app/analysis/tables/xdh_burden_results.csv',index=False)
print(d.to_string(index=False,float_format=lambda z:f'{z:.6g}'))
