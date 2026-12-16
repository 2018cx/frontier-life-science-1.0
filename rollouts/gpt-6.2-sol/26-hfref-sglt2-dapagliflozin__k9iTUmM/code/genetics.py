from pathlib import Path
import pandas as pd,numpy as np,json,gzip,math
from scipy.stats import norm
T=Path('/app/analysis/tables');D=Path('/app/data/raw'); co=json.loads((D/'ensemblvep').read_text());a,b=co['start'],co['end'];print('Ensembl GRCh38 locus',co['id'],co['seq_region_name'],a,b)
meta={x['accessionId']:x for x in json.loads((D/'gwasmeta').read_text())['_embedded']['studies']}
all_hits=[]
for f in sorted(T.glob('GCST*_chr16_region.tsv')):
 s=f.name.split('_')[0];m=meta[s]; print(s,m['reportedTrait'],m['initialSampleDescription'],m['discoverySampleAncestry'])
 d=pd.read_csv(f,sep='\t');ttn=pd.read_csv(T/f'{s}_chr2_region.tsv',sep='\t');print('coordinate checks',d.chromosome.unique(),d.base_pair_location.min(),d.base_pair_location.max(),ttn.chromosome.unique());
 ds={'gene':d[d.base_pair_location.between(a,b)],**{f'+/- {k//1000} kb': d[d.base_pair_location.between(a-k,b+k)] for k in [50000,250000,500000]}, 'TTN benchmark':ttn}
 for label,x in ds.items():
  if x.empty:print(label,'empty');continue
  z=x.sort_values('p_value').iloc[0];n=x.p_value.notna().sum(); print(label,'tested',n,'nominal p<.05',sum(x.p_value<.05),'min',z.rsid,z.base_pair_location,z.effect_allele,z.other_allele,z.effect_allele_frequency,'beta',z.get('beta',np.log(z.get('odds_ratio',np.nan))),'se',z.standard_error,'p',z.p_value,'Bonferroni',min(1,n*z.p_value)); all_hits.append([s,label,n,z.rsid,z.base_pair_location,z.effect_allele,z.other_allele,z.effect_allele_frequency,z.get('beta',np.log(z.get('odds_ratio',np.nan))),z.standard_error,z.p_value,min(1,n*z.p_value)])
 x=d[d.rsid.isin(['rs9934336','rs3813008','rs3116150','rs11646023','rs61742739','rs35976103'])].copy();print('local candidate tags (not instruments)',x[[y for y in ['rsid','variant_id','effect_allele_frequency','beta','odds_ratio','standard_error','p_value'] if y in d]].to_string(index=False));print('freq and median se SLC5A2',ds['gene'][['effect_allele_frequency','standard_error']].median().to_dict())
pd.DataFrame(all_hits,columns='study region n rsid pos EA OA EAF beta se p Bonferroni'.split()).to_csv(T/'gwas_top.tsv',sep='\t',index=False)
eq=json.loads((D/'gtexkidneyeqtl').read_text()); print('GTEx v8 API significant kidney cortex SLC5A2 eQTL rows',len(eq['data']))
cv=json.loads((D/'clinvars').read_text())['result']; print('ClinVar clinical records (candidates only):');
for i in cv['uids']:
 x=cv[i]; t=x['title']; c=x.get('germline_classification',{}); names=[z['trait_name'] for z in c.get('trait_set',[])];
 if any('glucosuria' in n.lower() for n in names) and ('Ter' in t or 'fs' in t or 'splice' in t.lower() or 'del' in t or 'Pathogenic'==c.get('description')): print(i,t,c.get('description'),c.get('review_status'),names)
