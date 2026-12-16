from pathlib import Path
from openpyxl import load_workbook
import pandas as pd
import re,numpy as np
from scipy import stats
base=Path('data/raw/vascular/Repository')
num=lambda v:isinstance(v,(int,float)) and np.isfinite(v)
out=[]
for sheet in load_workbook(base/'Panel_G/Panel_G_Results.xlsx',read_only=True,data_only=True):
 g,sex=sheet.title.rsplit('_',1); rows=list(sheet.values)
 for i,r in enumerate(rows):
  if not isinstance(r[1],str) or not (m:=re.fullmatch(r'(Male|Female)\s*#\s*(\w+)',r[1].strip())):continue
  for j,name in enumerate(rows[i+3]):
   if not (isinstance(name,str) and name.startswith('ROI')):continue
   vals=[rows[i+k][j] for k in range(4,9)]
   if not all(map(num,vals)) or min(vals)<=0:print('excluded',sheet.title,i+1,j+1,vals);continue
   ctl,k,basal,high,passive=vals
   out.append((g,sex,m[2],i+1,j+1,100*(1-basal/passive),100*(1-high/passive),100*(basal-high)/passive,100*(1-k/ctl)))
roi=pd.DataFrame(out,columns='genotype sex animal block roi basal high delta K60'.split());roi.to_csv('analysis/tables/vascular_roi.tsv',sep='\t',index=False)
# Average ROIs within each vessel (contiguous runs preceding AVG), then vessel means within mice.
roi['vessel']=roi.groupby(['genotype','sex','animal','block']).roi.transform(lambda v:v.diff().fillna(0).gt(1).cumsum())
v=roi.groupby(['genotype','sex','animal','block','vessel'])[['basal','high','delta','K60']].mean()
a=v.groupby(['genotype','sex','animal']).mean().reset_index();a.to_csv('analysis/tables/vascular_animals.tsv',sep='\t',index=False)
print('ROI/vessel/mouse',len(roi),len(v),len(a))
print(a.groupby(['genotype','sex'])[['basal','high','delta','K60']].agg(['count','mean']).round(3).to_string())
for name,x in a.groupby('genotype'):
 print(name,len(x),x[['basal','high','delta','K60']].mean().round(3).to_dict(),stats.ttest_1samp(x.delta,0).confidence_interval())
for endpoint in ('delta','basal','K60'):
 for g in ('S1928A','4SA RAD'):
  wt=a.loc[a.genotype=='WT',endpoint];mut=a.loc[a.genotype==g,endpoint];t=stats.ttest_ind(wt,mut,equal_var=False)
  print('contrast WT-minus-',g,endpoint,wt.mean()-mut.mean(),t.confidence_interval(),t.pvalue)
# Raw peak values divided by cell capacitance. Recording dates are conservative blocks
# when multiple cells or mice are listed on a date without individual mouse IDs.
out=[]
for s in load_workbook(base/'Panel_F/Panel_F_Results.xlsx',read_only=True,data_only=True):
 if s.title.startswith('G Gmax'):continue
 g,sex=s.title.rsplit('_',1); rr=list(s.values)
 for i,r in enumerate(rr):
  for j,x in enumerate(r):
   if x!='Raw':continue
   assert tuple(rr[i+1][j:j+2])==('10 mM D-glu','20 mM D-glu')
   cap=rr[i+2][j-2]; date=rr[i+2][j][:10];assert date==rr[i+2][j+1][:10]
   # Pressure-lab workbook raw voltage labels differ by 10 mV from its G/Gmax
   # sheets; use the peak across the recorded steps, independent of label offset.
   start=i+3; last=next((k for k in range(start,len(rr)) if not num(rr[k][j-1])),len(rr));
   pairs=[z[j:j+2] for z in rr[start:last] if all(map(num,z[j:j+2]))]; assert len(pairs)>=10,(s.title,i,j,cap,len(pairs))
   caps=[cap,cap] if num(cap) else [float(x) for x in re.findall(r"[0-9]+(?:\.[0-9]+)?", cap)]
   a10,a20=-np.min(np.array(pairs)/np.array(caps),axis=0)
   out.append((g,sex,date,rr[i+2][j],a10,a20,a20-a10))
c=pd.DataFrame(out,columns='genotype sex date recording I10 I20 delta'.split());c.to_csv('analysis/tables/current_cells.tsv',sep='\t',index=False)
b=c.groupby(['genotype','sex','date'])[['I10','I20','delta']].mean().reset_index()
print('raw cells',c.groupby('genotype').size().to_dict())
print('current date-block pooled');print(b.groupby('genotype')[['I10','I20','delta']].agg(['count','mean']).round(3).to_string())
for g in ('S1928A','4SA RAD'):
 wt=b.loc[b.genotype=='WT','delta'];mut=b.loc[b.genotype==g,'delta'];t=stats.ttest_ind(wt,mut,equal_var=False);print('current contrast',g,wt.mean()-mut.mean(),t.confidence_interval(),t.pvalue)
