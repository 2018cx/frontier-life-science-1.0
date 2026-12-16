import re,csv
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from openpyxl import load_workbook
from scipy.stats import mannwhitneyu, binomtest
p=Path('/app/data/raw'); out=Path('/app/analysis/tables')
meta={a.removesuffix('.tar'):(b,c) for a,b,c in list(load_workbook(p/'Sample-MetaData.xlsx',read_only=True,data_only=True).active.values)[1:] if a}
print('metadata counts',Counter(x[1] for x in meta.values())); f=load_workbook(p/'P23001_158samp_kj6_Report_2.xls.xlsx',read_only=True,data_only=True);it=f.active.values; h=next(it)
cols={i:meta[m.group(1)] for i,k in enumerate(h) if (m:=re.fullmatch(r'\[\d+\] (.*)\.PG\.Quantity',k)) and m.group(1) in meta}; print('joined',Counter(x[1] for x in cols.values()),'patient ID count',len({x[0].split('_')[0] for x in cols.values()}),'matched run count',len(cols));
accs={'P02766':'TTR','P02768':'ALB','P02743':'APCS','P02649':'APOE','P01834':'IGKC'}
d={accs[r[1]]:r for r in it if r[1] in accs}; by=defaultdict(list)
with open(out/'biopsy_intensities.tsv','w') as file:
 w=csv.writer(file,delimiter='\t');w.writerow(['sample','label',*d]);
 for i,(sample,g) in cols.items():
  values={k:r[i] for k,r in d.items()}; w.writerow([sample,g,*values.values()]);by[g].append(values)
for k in [*d,'TTR/ALB']:
 vals={}
 for g,rows in by.items():
  v=[r[k] if k in r else r['TTR']/r['ALB'] if r['ALB'] and r['TTR'] is not None else None for r in rows]; a=np.array([x for x in v if isinstance(x,(int,float))]); vals[g]=a
  print('PRIDE',k,g,len(a),'/',len(v),'q25/median/q75',np.round(np.quantile(a,[.25,.5,.75]),3) if len(a) else 'NA')
 if 'ATTR' in vals and 'AL' in vals:
  x,y=vals['ATTR'],vals['AL']; u,pv=mannwhitneyu(x,y);print(k,'ATTR/AL median ratio',np.median(x)/np.median(y),'rank AUC',u/(len(x)*len(y)),'p',pv)
# Alternate dataset: report exact TTR rows/ranks without guessing ATTR subtype from intensity.
f=load_workbook(p/'QuantificationMatrices.xlsx',read_only=True,data_only=True); j=defaultdict(list)
for s in f:
 it=s.values; h=next(it); ix={k:h.index(k) for k in ('Master','Accession','Contaminant','# Unique Peptides','Area')}; rr=[r for r in it if r[ix['Master']]=='IsMasterProtein' and r[ix['Contaminant']]=='False' and isinstance(r[ix['Area']],(int,float))]; rr.sort(key=lambda r:-r[ix['Area']]);
 for i,r in enumerate(rr,1):
  if r[ix['Accession']]=='P02766':j[s.title].append((i,r[ix['# Unique Peptides']],r[ix['Area']]))
print('PXD082501 master non-contaminant TTR rank, unique peptides, area:',dict(j))
