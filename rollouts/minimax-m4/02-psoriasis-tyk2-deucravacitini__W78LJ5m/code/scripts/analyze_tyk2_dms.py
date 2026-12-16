import pandas as pd, numpy as np, json, re, glob, os
from scipy.stats import spearmanr, norm
files={os.path.basename(f).replace('_scores.csv',''):f for f in glob.glob('/app/analysis/data/0000127*_scores.csv')}
meta=json.load(open('/app/analysis/raw/mavedb_00001270-a_score_sets.json'))
titles={x['urn'].split(':')[-1]:x['title'] for x in meta}
meta2=json.load(open('/app/analysis/raw/mavedb_00001271-a_score_sets.json')); titles['00001271-a-1']=meta2[0]['title']
variants=['p.Pro1104Ala','p.Ala928Val','p.Ile684Ser']
out={'score_sets':{},'variants':{}}
parsed={}
for key,f in files.items():
 d=pd.read_csv(f); d['score']=pd.to_numeric(d.score,errors='coerce');d['se']=pd.to_numeric(d.se,errors='coerce')
 d['pos']=d.hgvs_pro.str.extract(r'p\.[A-Za-z]{3}(\d+)')[0].astype(float)
 d['alt']=d.hgvs_pro.str.extract(r'p\.[A-Za-z]{3}\d+([A-Za-z]{3})$')[0]
 d['is_stop']=d.alt.eq('Ter'); d['is_missense']=~d.is_stop
 d['z']=d.score/d.se
 parsed[key]=d
 miss=d[d.is_missense & d.score.notna()]; stop=d[d.is_stop & d.score.notna()]
 out['score_sets'][key]={'title':titles.get(key),'n':len(d),'missense_n':len(miss),'stop_n':len(stop),
   'missense_median':float(miss.score.median()),'stop_median':float(stop.score.median()),
   'missense_mean':float(miss.score.mean()),'stop_mean':float(stop.score.mean()),
   'spearman_abundance':None}
for key,d in parsed.items():
 if key=='00001271-a-1': continue
 a=parsed['00001271-a-1'][['hgvs_pro','score']].rename(columns={'score':'abundance'})
 x=d[['hgvs_pro','score']].dropna().merge(a,on='hgvs_pro').dropna()
 rho,p=spearmanr(x.score,x.abundance)
 out['score_sets'][key]['spearman_abundance']={'rho':float(rho),'p':float(p),'n':len(x)}
for v in variants:
 vv={'hgvs_pro':v}
 for key,d in parsed.items():
  r=d[d.hgvs_pro==v]
  if len(r)==0: continue
  r=r.iloc[0]; miss=d[d.is_missense & d.score.notna()]
  vv[key]={'title':titles.get(key),'score':float(r.score),'se':float(r.se),'z':float(r.z),
          'two_sided_normal_p':float(2*norm.sf(abs(r.z))),
          'missense_percentile':float((miss.score<r.score).mean()*100),
          'n_missense_below':int((miss.score<r.score).sum()),'n_missense':len(miss)}
 # all substitutions at position
 for key in ['00001271-a-1','00001270-a-6','00001270-a-9']:
  d=parsed[key]; pos=int(re.search(r'(\d+)',v).group(1)); x=d[d.pos==pos].sort_values('score')
  vv[key]['position_profile']=x[['hgvs_pro','score','se','z']].to_dict('records')
  vv[key]['position_rank']=int((x.hgvs_pro==v).idxmax() if False else (x.hgvs_pro.to_numpy()==v).nonzero()[0][0]+1)
 out['variants'][v]=vv
json.dump(out,open('/app/analysis/results/tyk2_dms_analysis.json','w'),indent=1)
print(json.dumps(out,indent=1))
