from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import fisher_exact
DER=Path('/app/data/derived')
for source in ['genomes','exomes']:
 df=pd.read_csv(DER/'GLA_ClinVar_vs_gnomAD_variant_simple.tsv',sep='\t') if (DER/'GLA_ClinVar_vs_gnomAD_variant_simple.tsv').exists() else None
 if df is None:
  files=list(DER.glob('GLA_ClinVar_vs_gnomAD*'))
  print('INPUT',source,files)
  df=pd.read_csv(DER/'GLA_ClinVar_vs_gnomAD_exact_simple.tsv',sep='\t')
 obs=df[df[f'{source}_present']==1]
 print('exact population control',source)
 for grp in ['P_L','not_P_L']:
  sub=obs[obs.group==grp];n=len(df[df.group==grp]);present=len(sub);beyond=int((sub[f'{source}_AF']>1e-4).sum())
  print(grp,'n',n,'present',present,'rare<1e4',present-beyond)
 print('subset table uncompressed retained completeoriginal',len(df))
# map evidentiary statistical diagnostic higher penalties caution effect
v=pd.read_csv(DER/'GLA_pathogenic_site_monomerSASA.tsv',sep='\t')
pol=pd.read_csv(DER/'GLA_DGJ_short_polar_contacts.tsv',sep='\t')
site=set(pol.position)
v['pocket']=v.position.isin(site)
# raw Fisher all 249 unique models lack dep indep only descriptor not proof causality categoricalbes
print('exposure_fisher',fisher_exact([[len(v[(v.PLP_variants>0)&(v.pocket)]),len(v[(v.PLP_variants>0)&(~v.pocket)])],[len(v[(v.PLP_variants==0)&(v.pocket)]),len(v[(v.PLP_variants==0)&(~v.pocket)])]]))
# domain loop Glu203 exp evidence via total model domain1 1..270 domain2 271..429 superpose relext2 strict counts branch relevant
# body outputs coverage cue important "3D domain effect don't overstate domain boundaries"
c=pd.read_csv(DER/'GLA_Calpha_comparisons.csv');print('small_command_apoboundcal pha',c.to_dict('records'))
print('population R363H genomic',pd.read_csv(DER/'GLA_ClinVar_vs_gnomAD_exact_simple.tsv',sep='\t').query('accession=="VCV000222141"').T.to_string())
# Typos report target P_L matches count 1e4 based equality fraction correct labels no exclusion no placements
