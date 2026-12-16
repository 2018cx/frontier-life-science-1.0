import json,re,collections,pandas as pd,numpy as np
D=json.load(open('/app/data/raw/clinvar_ttr_summaries.json'))
rows=[]
for uid,v in D.items():
 g=v.get('germline_classification',{})
 desc=g.get('description',''); review=g.get('review_status','')
 cons=v.get('molecular_consequence_list') or []
 pc=v.get('protein_change') or ''
 # sequence variant protein change, exclude structural/cnv/multiple alleles
 if not pc or not re.match(r'^[A-Z][0-9]+[A-Z]$',pc): continue
 if not any(c in ('missense variant','inframe deletion','inframe insertion','nonsense','frameshift variant','start lost','stop gained') for c in cons): continue
 m=re.match(r'^([A-Z])([0-9]+)([A-Z])$',pc); wt,pos,mut=m.group(1),int(m.group(2)),m.group(3)
 rows.append({'uid':uid,'accession':v.get('accession_version'),'title':v.get('title'),'protein_change_full':pc,'wt':wt,'pos_full':pos,'mut':mut,'precursor_pos':pos,'mature_pos':pos-20,'classification':desc,'review_status':review,'consequences':';'.join(cons),'canonical_spdi':(v.get('variation_set') or [{}])[0].get('canonical_spdi'),'traits':';'.join(t.get('trait_name','') for t in g.get('trait_set',[]))})
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/tables/clinvar_ttr_protein_variants.tsv',sep='\t',index=False)
print('all protein-altering records',len(df),'unique changes',df.protein_change_full.nunique())
print(df.classification.value_counts())
# P/LP sets
pl=df[df.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])].copy()
pl['criteria']=pl.review_status.str.startswith('criteria provided')
print('\nP/LP records',len(pl),'unique changes',pl.protein_change_full.nunique(),'criteria',pl.criteria.sum(),'unique criteria changes',pl.loc[pl.criteria,'protein_change_full'].nunique())
print(pl.groupby(['classification','review_status']).size().to_string())
print('\nP/LP unique changes by mature position:')
for p,g in pl.groupby('mature_pos'):
 print(p,sorted(g.protein_change_full.unique()),sorted(g.classification.unique()))
# high confidence unique
hc=pl[pl.criteria]
print('\nhigh-confidence P/LP unique changes',hc.protein_change_full.nunique(),'positions',hc.mature_pos.nunique())
print('mature positions',sorted(hc.mature_pos.unique()))
print('n records per position',hc.groupby('mature_pos').size().sort_values(ascending=False).head(20).to_string())
# save subsets
pl.to_csv('/app/analysis/tables/clinvar_ttr_PLP.tsv',sep='\t',index=False); hc.to_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t',index=False)
# benign/likely benign controls
bl=df[df.classification.isin(['Benign','Likely benign','Benign/Likely benign'])]
print('\nB/LB records',len(bl),'unique',bl.protein_change_full.nunique(),'criteria',bl.review_status.str.startswith('criteria provided').sum())
