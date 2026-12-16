#!/usr/bin/env python3
import json, math
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
AIDS=[1645849,1645850]
full={a:json.load(open(f'/app/analysis/raw/pubchem_aid_{a}_full.json'))['PC_AssaySubmit'] for a in AIDS}
conc={a:json.load(open(f'/app/analysis/raw/pubchem_aid_{a}_concise.json'))['Table'] for a in AIDS}
cid_of={}
for a,t in conc.items():
 cols=t['Columns']['Column']
 for r in t['Row']:
  d=dict(zip(cols,r['Cell'])); cid_of[(a,d['SID'])]=d['CID']

def results(a): return {r['tid']:r for r in full[a]['assay']['descr']['results']}
def val(row,tid):
 for x in row['data']:
  if x['tid']==tid:
   v=x['value']; return next(iter(v.values()))
 return None

def fourpl(x,log_ic50,hill,bottom,top):
 return bottom+(top-bottom)/(1+10**((np.log10(x)-log_ic50)*hill))

def fit_curve(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float)
 p0=[np.log10(np.median(x)),1.0,float(np.clip(min(y),-199,99)),float(np.clip(max(y),-199,99))]
 bounds=([np.log10(min(x))-2,-5,-200,-200],[np.log10(max(x))+2,5,100,100])
 popt,pcov=curve_fit(fourpl,x,y,p0=p0,bounds=bounds,maxfev=100000)
 pred=fourpl(x,*popt); ss=np.sum((y-pred)**2); r2=1-ss/np.sum((y-y.mean())**2)
 return {'log10_ic50_uM':float(popt[0]),'ic50_uM':float(10**popt[0]),'hill':float(popt[1]),'bottom':float(popt[2]),'top':float(popt[3]),'r2':float(r2)}

out={}
for a in AIDS:
 R=results(a)
 data=full[a]['data']
 rows=[]
 for row in data:
  sid=str(row['sid']); cid=cid_of.get((a,sid))
  reps=[]
  for rep,(pot_tid,act_tids) in enumerate([(2,range(15,26)),(27,range(40,51)),(52,range(65,76))],1):
   x=[R[t]['tc']['concentration'] for t in act_tids]; y=[val(row,t) for t in act_tids]
   if any(v is None for v in y): continue
   f=fit_curve(x,y)
   reps.append({'replicate':rep,'submitted_ac50_uM':val(row,pot_tid),'submitted_efficacy_pct':val(row,pot_tid+1),
                'x_uM':x,'y_pct_activity':y,'independent_4pl_fit':f})
  if reps:
   sv=[r['submitted_ac50_uM'] for r in reps if r['submitted_ac50_uM'] is not None]
   rows.append({'sid':sid,'cid':cid,'replicates':reps,'median_submitted_ac50_uM':float(np.median(sv)) if len(sv)==len(reps) else None,
                'median_independent_ic50_uM':float(np.median([r['independent_4pl_fit']['ic50_uM'] for r in reps]))})
 df=pd.DataFrame([{'sid':r['sid'],'cid':r['cid'],'median_submitted_ac50_uM':r['median_submitted_ac50_uM'],'median_independent_ic50_uM':r['median_independent_ic50_uM']} for r in rows])
 active=df.dropna(subset=['median_submitted_ac50_uM']).sort_values('median_submitted_ac50_uM')
 df.to_csv(f'/app/analysis/results/pubchem_aid_{a}_compound_potency.tsv',sep='\t',index=False)
 target=next(r for r in rows if r['cid']=='134821691')
 rank=int(active.index[active.cid=='134821691'][0])+1 if (active.cid=='134821691').any() else None
 out[str(a)]={'title':full[a]['assay']['descr']['name'],'n_compounds':len(rows),'target':target,
   'target_rank_by_submitted_ac50_among_quantified':rank,'n_quantified':len(active),'all_compounds':df.to_dict('records')}
json.dump(out,open('/app/analysis/results/ncgc_jak_qhts_analysis.json','w'),indent=1)
print(json.dumps(out,indent=1))
