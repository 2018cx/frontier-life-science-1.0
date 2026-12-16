import pandas as pd,numpy as np
from scipy.stats import fisher_exact
meta=pd.read_csv('ena/PRJNA1416403/sample_metadata.tsv',sep='\t')
v=pd.read_csv('ena/PRJNA1416403/all_alt_frequencies.tsv.gz',sep='\t')
rows=[]
for _,m in meta.iterrows():
 d={}
 for alt,aa in [('C','L'),('G','V')]:
  z=v[(v.pos==133)&(v.alt==alt)].iloc[0]
  d[f'{aa}_count']=int(z[f'{m.run}_count']);d[f'{aa}_depth']=int(z[f'{m.run}_depth']);d[f'{aa}_fraction']=float(z[f'{m.run}_frac'])
 d['any_I38_LV_count']=d['L_count']+d['V_count'];d['depth']=d['L_depth'];d['any_fraction']=d['any_I38_LV_count']/d['depth']
 d['detected_ge5pct']=d['any_fraction']>=.05
 rows.append({**m.to_dict(),**d})
x=pd.DataFrame(rows);x.to_csv('ena/PRJNA1416403/i38_sample_counts.tsv',sep='\t',index=False)
print(x[['run','drug','tissue','replicate','L_count','V_count','depth','L_fraction','V_fraction','any_fraction','detected_ge5pct']].sort_values(['drug','tissue','replicate']).to_string(index=False))
for label,sub in [('baloxavir',x[x.drug=='Baloxavir']),('nonbaloxavir',x[x.drug!='Baloxavir']),('control',x[x.drug=='Control'])]:
 print(label,'n',len(sub),'detected',int(sub.detected_ge5pct.sum()),'pooled L',int(sub.L_count.sum()),'pooled V',int(sub.V_count.sum()),'depth',int(sub.depth.sum()),'L frac',sub.L_count.sum()/sub.depth.sum(),'V frac',sub.V_count.sum()/sub.depth.sum(),'max any',sub.any_fraction.max())
b=x[x.drug=='Baloxavir'];n=x[x.drug!='Baloxavir'];c=x[x.drug=='Control']
for comp,other in [('all_nonbaloxavir',n),('control',c)]:
 table=[[int(b.detected_ge5pct.sum()),len(b)-int(b.detected_ge5pct.sum())],[int(other.detected_ge5pct.sum()),len(other)-int(other.detected_ge5pct.sum())]]
 print('sample detection fisher baloxavir vs',comp,table,'OR,p',fisher_exact(table))
 for aa in ['L','V']:
  a=int(b[f'{aa}_count'].sum());bd=int(b.depth.sum());o=int(other[f'{aa}_count'].sum());od=int(other.depth.sum())
  print(aa,'pooled fisher',[[a,bd-a],[o,od-o]],fisher_exact([[a,bd-a],[o,od-o]]))
# tissue-specific
for tissue in ['Brain','Lung']:
 bb=b[b.tissue==tissue];cc=c[c.tissue==tissue]
 print(tissue,'baloxavir detected',int(bb.detected_ge5pct.sum()),'/',len(bb),'control',int(cc.detected_ge5pct.sum()),'/',len(cc),'fractions',bb.any_fraction.round(4).tolist(),'control max',cc.any_fraction.max())
