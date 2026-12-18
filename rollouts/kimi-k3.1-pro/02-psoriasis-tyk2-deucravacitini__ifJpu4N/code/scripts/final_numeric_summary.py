from pathlib import Path
import math,json
import pandas as pd
# Derived only from downloaded datasets/raw per-SID records in PubChem assaysummary
A=json.load(open('/app/data/raw/pubchem/assaysummary.json'));cols=A['Table']['Columns']['Column']
r=[dict(zip(cols,x['Cell'])) for x in A['Table']['Row']]
for aid in ['1579115','1579114','1579116','1579117','2011264','1579030','1579031','1579032','1579033','1579034','1579036']:
 p=[x for x in r if x['AID']==aid]
 for x in p:
  print(aid,x['Activity Name'],x['Activity Value [uM]'],x['Target Accession'],x['Assay Name'])
# Match pairs on target probes; IC50 ratio does not disambiguate Ki compare explicitly
for i,j in [('1579115','1579114'),('1579115','1579117')]:
 a=next(float(x['Activity Value [uM]']) for x in r if x['AID']==i)
 b=next(float(x['Activity Value [uM]']) for x in r if x['AID']==j)
 print('Ratio',i,'versus',j,'selectivity/fold comparison',a/b,'other/reference inverse',b/a)
# raw per-composition records assured assay ids correctly no ChEMBL target / activity query called: pubchem public records contain curation-derived activity claims clearly graded
for phen,beta,se,p,af,afca,afco in [('registry psoriasis',-.303259,.0406229,8.31572e-14,.0301811,.0227622,.0303775),('vulgaris subset',-.384316,.0525205,2.52755e-13,.030226,.0209947,.0303775),('arthropathy',-.466039,.0729446,1.6704e-10,.0302921,.0193167,.0304415)]:
 print(phen,'beta',beta,'se',se,'z',beta/se,'OR',math.exp(beta),'95CI',math.exp(beta-1.96*se),math.exp(beta+1.96*se),'from raw p',p,'freqs',afca,afco)
# carrier response main genes survival frequencies table (cannot p value from 2 independent donors)
n=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
m=pd.read_csv('/app/analysis/tables/GSE216458_verified_design.csv',index_col=0)
for cond in ['IL23','IL12']:
 control=[m.index[(m.subject==f'HC{i}')&(m.condition==cond)].item() for i in [1,2,3,4,5,6,8,9,10]]
 base=[m.index[(m.subject==f'HC{i}')&(m.condition=='unstim')].item() for i in [1,2,3,4,5,6,8,9,10]]
 sub=['TYK2_P1104A_1','TYK2_P1104A_2']
 treated=[m.index[(m.subject==x)&(m.condition==cond)].item() for x in sub]
 unstim=[m.index[(m.subject==x)&(m.condition=='unstim')].item() for x in sub]
 controls=n[control].values-n[base].values;carrier=n[treated].values-n[unstim].values
 print('SOCS3',cond,'healthy',controls[n.index.get_loc('SOCS3'),:].tolist(),'P1104A',carrier[n.index.get_loc('SOCS3'),:].tolist())
 # Alternative expression IMU not causation but response (PIM1 positive by IL23 negative compared healthy)
 for gene in ['SOCS3','PIM1','STAT3']:
  print(cond,gene,'carriers',carrier[n.index.get_loc(gene),:].tolist(),'mean healthy',controls[n.index.get_loc(gene),:].mean())
