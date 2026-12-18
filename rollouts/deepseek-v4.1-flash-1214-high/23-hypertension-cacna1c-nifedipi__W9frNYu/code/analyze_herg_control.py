import json,re,numpy as np
from scipy.stats import spearmanr
p='/app/analysis/raw/pubchem_assay_588834_NCGC.json'
j=json.load(open(p))['PC_AssaySubmit']; fields={x['tid']:x['name'] for x in j['assay']['descr']['results']}
rows=[]
for s in j['data']:
 pts=[]
 for d in s['data']:
  name=fields[d['tid']]; m=re.match(r'Activity at ([\d.]+) uM',name)
  if m and 'fval' in d['value']: pts.append((float(m.group(1)),float(d['value']['fval'])))
 x=np.array([v[0] for v in pts]); y=np.array([v[1] for v in pts])
 rho,pv=spearmanr(x,y)
 rows.append({'sid':s['sid'],'n_points':len(pts),'concentration_range_uM':[float(x.min()),float(x.max())],'response_percent_control_min_max':[float(y.min()),float(y.max())], 'spearman_rho':rho,'spearman_p':pv,'points':pts})
open('/app/analysis/output/herg_control_stats.json','w').write(json.dumps(rows,indent=2))
for r in rows: print(r)
