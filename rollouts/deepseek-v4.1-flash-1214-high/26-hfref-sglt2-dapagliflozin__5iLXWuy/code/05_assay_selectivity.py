import json,pandas as pd,numpy as np
p='/app/analysis/data/pubchem_9887712_assaysummary.json';x=json.load(open(p)); cols=x['Table']['Columns']['Column'];rows=[r['Cell'] for r in x['Table']['Row']];d=pd.DataFrame(rows,columns=cols)
for c in ['Activity Value [uM]']:d[c]=pd.to_numeric(d[c],errors='coerce')
sel=d[d['Target Accession'].isin(['P31639','P13866']) & d['Activity Value [uM]'].notna()].copy()
# only same metric within each PMID; require exactly >=1 mean each. If duplicates use geometric mean per target by PMID/metric.
sel=sel[sel['Activity Name'].isin(['IC50','EC50','Ki'])]
out=[]
sel=sel[sel['PubMed ID'].notna() & (sel['PubMed ID'].astype(str)!='')]
for (pmid,metric),g in sel.groupby(['PubMed ID','Activity Name']):
 s2=g[g['Target Accession']=='P31639']['Activity Value [uM]'].values
 s1=g[g['Target Accession']=='P13866']['Activity Value [uM]'].values
 if len(s1) and len(s2):
  # average duplicates on log scale
  a1=np.exp(np.mean(np.log(s1)));a2=np.exp(np.mean(np.log(s2)))
  out.append({'pubmed':pmid,'metric':metric,'sglt2_uM':a2,'sglt1_uM':a1,'ratio_1_over_2':a1/a2,'n1':len(s1),'n2':len(s2)})
o=pd.DataFrame(out).sort_values('pubmed');o.to_csv('/app/analysis/out/pubchem_head_to_head_selectivity.tsv',sep='\t',index=False)
print(o.to_string(index=False))
print('n independent publications',o.pubmed.nunique(),'pairs',len(o),'ratio min/median/max',o.ratio_1_over_2.min(),o.ratio_1_over_2.median(),o.ratio_1_over_2.max())
print('all assay groups ratio geometric mean',np.exp(np.log(o.ratio_1_over_2).mean()))
# current head-to-head AIDs explicit
print('\n318036/318037 EC50 ratio',1390/1.1)
