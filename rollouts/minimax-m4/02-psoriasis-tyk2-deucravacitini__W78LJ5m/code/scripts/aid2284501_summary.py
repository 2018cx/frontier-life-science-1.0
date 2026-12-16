import pandas as pd,numpy as np,json
d=pd.read_csv('/app/analysis/results/pubchem_aid_2284501_raw_parsed.tsv',sep='\t')
refs=d[d.group=='reference'].copy()
out={'assay':'PubChem AID 2284501, recombinant TYK2 functional inhibition assay','references':[]}
for cid,g in refs.groupby('cid'):
 r={'cid':int(cid),'name':g.comment.iloc[0],'replicates':[]}
 for _,x in g.sort_values('bioreplicate').iterrows():
  vals=[x[f'inhib_{i}'] for i in range(8)]
  r['replicates'].append({'bioreplicate':int(x.bioreplicate),'reported_ic50_uM':None if pd.isna(x.rep1_ic50_uM if x.bioreplicate==1 else x.rep2_ic50_uM) else float(x.rep1_ic50_uM if x.bioreplicate==1 else x.rep2_ic50_uM),
    'reported_text':x.reported,'r2':float(x.rep1_r2 if x.bioreplicate==1 else x.rep2_r2),
    'hill':float(x.rep1_hill if x.bioreplicate==1 else x.rep2_hill),
    'percent_inhibition':[float(v) for v in vals],'max_percent_inhibition':float(max(vals)),'percent_inhibition_at_10uM':float(vals[-1])})
 out['references'].append(r)
json.dump(out,open('/app/analysis/results/aid2284501_reference_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
