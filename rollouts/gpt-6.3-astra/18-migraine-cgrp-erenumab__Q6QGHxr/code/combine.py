import gzip,json,pandas as pd,numpy as np
from scipy.stats import norm
from regions import genes
for g in ['CALCA','CALCRL','RAMP1']:
 d=pd.read_table(g+'.tsv',dtype={'#chrom':str});c=d['#chrom'][0];s,e=genes[g,c];d=d[d.af_alt.between(.01,.99)&d.pos.between(s-50000,e+50000)].copy();t=pd.read_table('uk'+g+'.tsv');t=t[(t.low_confidence_EUR==False)&t.af_controls_EUR.between(.01,.99)].copy();mapped={}
 for l in gzip.open('chain.gz','rt'):
  a=l.split()
  if not a:continue
  if a[0]=='chain':ok=a[2]=='chr'+c and a[7]==a[2] and a[9]=='+' and int(a[5])<e+50000 and int(a[6])>=s-50000;x=int(a[5]);y=int(a[10]);continue
  if ok:
   if x<e+50000 and x+int(a[0])>=s-50000:
    for p in d.pos[(d.pos>x)&(d.pos<=x+int(a[0]))]:mapped.setdefault(p,p+y-x)
   if len(a)==3:x+=int(a[0])+int(a[1]);y+=int(a[0])+int(a[2])
 d['hg19']=d.pos.map(mapped);m=d.merge(t.rename(columns={'pos':'hg19'}),on=['hg19','ref','alt']);w=1/m.sebeta**2;v=1/m.se_EUR**2;m['B']=(m.beta*w+m.beta_EUR*v)/(w+v);m['P']=2*norm.sf(abs(m.B)*np.sqrt(w+v));m['het']=2*norm.sf(abs(m.beta-m.beta_EUR)/np.sqrt(m.sebeta**2+m.se_EUR**2));m['ukp']=10**(-m.neglog10_pval_EUR);m.sort_values('P').to_csv(g+'.meta',index=False);print(g,len(m),m.loc[[m.P.idxmin(),m.ukp.idxmin()],['pos','rsids','ref','alt','beta','pval','beta_EUR','ukp','B','P','het']].to_string(index=False))
for j in json.load(open('caps'))['studies']:
 print(j['protocolSection']['identificationModule']['nctId'],j['protocolSection']['designModule']['designInfo']['allocation']);o=next(o for o in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if 'Post-capsaicin' in o['title']);
 for a in o['classes'][:3]:
  y=[float(r['value']) for r in a['categories'][0]['measurements']];print(a['title'],y,round(y[-1]/y[-2],3))
