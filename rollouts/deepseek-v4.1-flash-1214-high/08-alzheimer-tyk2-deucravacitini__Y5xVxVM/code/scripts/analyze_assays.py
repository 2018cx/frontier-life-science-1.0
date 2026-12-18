import requests,io,os
import pandas as pd
sel={
'1579111':('JAK1 JH1 binding HTRF','2019'),
'1579112':('JAK2 JH1 binding HTRF','2019'),
'1579113':('JAK3 JH1 binding HTRF','2019'),
'1579114':('TYK2 JH1 binding HTRF','2019'),
'1579115':('TYK2 JH2 binding HTRF','2019'),
'1579116':('TYK2 JH2 binding (Ki)','2019'),
'1579117':('JAK1 JH2 binding HTRF','2019'),
'1579023':('JAK1/TYK2 IFN-alpha STAT reporter','2019'),
'1579024':('TYK2 IFN-alpha STAT5 whole blood','2019'),
'1579030':('TYK2 IFN-alpha STAT5 PBMC','2019'),
'1579031':('TYK2 IL-23 STAT3 PBMC','2019'),
'1579032':('JAK2 EPO STAT5 TF1','2019'),
'1579033':('JAK1/JAK3 IL-2 STAT5 PBMC','2019'),
'1579034':('JAK1 IL-6 STAT5 PBMC','2019'),
'1579035':('JAK1 IL-13 STAT6 PBMC','2019'),
'1579036':('JAK2 TPO STAT5 whole blood','2019'),
'1579037':('JAK1/JAK3 IL-2 STAT5 whole blood','2019'),
'1579038':('JAK1/JAK2 IL-6 STAT3 whole blood','2019'),
'1975484':('JAK1 JH2 Kd','2021'),
'2011264':('TYK2 JH2 Kd','2021'),
'2011265':('JAK1 JH2 Kd','2021'),
'2239101':('JAK1 JH2 displacement','2025')}
os.makedirs('/app/analysis/drug/assays',exist_ok=True)
rows=[]
for aid,(label,series) in sel.items():
 fp=f'/app/analysis/drug/assays/AID{aid}.csv'
 if not os.path.exists(fp):
  u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV?cid=134821691'
  for attempt in range(3):
   try:
    r=requests.get(u,timeout=90); r.raise_for_status(); open(fp,'wb').write(r.content); break
   except Exception:
    if attempt==2: raise
 d=pd.read_csv(fp,skiprows=[1,2,3,4,5])
 if len(d)!=1: raise RuntimeError((aid,len(d)))
 x=d.iloc[0]
 rows.append({'aid':int(aid),'series':series,'label':label,'activity':x['PubChem Standard Value'],'relation':x['Standard Relation'],'value':x['Standard Value'],'units':x['Standard Units'],'outcome':x['PUBCHEM_ACTIVITY_OUTCOME']})
d=pd.DataFrame(rows); d.to_csv('/app/analysis/outputs/drug_assay_values.csv',index=False)
print(d.to_string(index=False))
def val(aid): return float(d.loc[d.aid.eq(aid),'value'].iloc[0])
def rel(aid): return d.loc[d.aid.eq(aid),'relation'].iloc[0]
ratios=[]
for series,tyk,comparators in [
 ('2019 direct JH2',1579115,[1579117]),
 ('2021 direct JH2 Kd',2011264,[2011265]),
 ('2019 functional vs TYK2 whole blood',1579024,[1579033,1579034,1579035,1579037,1579038,1579032,1579036])]:
 for c in comparators:
  lab=d.loc[d.aid.eq(c),'label'].iloc[0]
  ratios.append({'series':series,'denominator_aid':tyk,'comparator_aid':c,'comparator':lab,'ratio':val(c)/val(tyk),'comparator_relation':rel(c),'denominator_relation':rel(tyk)})
# Direct catalytic-domain comparisons against TYK2 JH2 in same assay series.
for c in [1579111,1579112,1579113,1579114]:
 ratios.append({'series':'2019 direct catalytic vs TYK2 JH2','denominator_aid':1579115,'comparator_aid':c,'comparator':d.loc[d.aid.eq(c),'label'].iloc[0],'ratio':val(c)/val(1579115),'comparator_relation':rel(c),'denominator_relation':rel(1579115)})
rat=pd.DataFrame(ratios); rat.to_csv('/app/analysis/outputs/drug_assay_ratios.csv',index=False)
print('\nPAIRED RATIOS (comparator value / TYK2 comparator)')
print(rat.to_string(index=False,float_format=lambda x:f'{x:.3g}'))
