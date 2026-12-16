import pandas as pd,re
h1=pd.read_csv('ena/PRJNA573567/i38_screen.tsv',sep='\t');h1=h1[h1.subtype=='PA_H1N1pdm']
h3=pd.read_csv('ena/PRJNA573567/i38_screen_H3N2.tsv',sep='\t')
x=pd.concat([h1,h3],ignore_index=True).sort_values(['patient','timepoint'])
def parse(s):
 d={}
 if isinstance(s,str) and s:
  for z in s.split(';'):
   k,v=z.split(':');d[k]=float(v)
 return d
x['alts']=x.alt_fraction.map(parse);x['max_alt']=x.alts.map(lambda d:max(d.values()) if d else 0);x['max_alt_aa']=x.alts.map(lambda d:max(d,key=d.get) if d else '')
rows=[]
for p,g in x.groupby('patient'):
 if len(g)<2:continue
 g=g.sort_values('timepoint');first=g.iloc[0]
 later=g.iloc[1:]
 # exclude low-depth calls <100 probe reads for major emergence
 elig=later[(later.probe_positive>=100)&(later.max_alt>=.05)]
 rows.append(dict(patient=p,subtype=first.subtype,n_timepoints=len(g),earliest_timepoint=int(first.timepoint),earliest_depth=int(first.probe_positive),earliest_I_fraction=first.I_fraction,
  later_major_variant=';'.join(f'{r.timepoint}:{r.max_alt_aa}:{r.max_alt:.4f}' for _,r in elig.iterrows()),major_emergence=len(elig)>0))
s=pd.DataFrame(rows);s.to_csv('ena/PRJNA573567/serial_series_summary.tsv',sep='\t',index=False)
print('multi-timepoint patients',len(s),'major emergence',int(s.major_emergence.sum()))
print(s[s.major_emergence].to_string(index=False))
print('\nby subtype')
print(s.groupby('subtype').agg(series=('patient','size'),major_emergence=('major_emergence','sum')).to_string())
# variant counts among major calls
from collections import Counter
c=Counter()
for z in s[s.major_emergence].later_major_variant:
 for q in z.split(';'):
  c[q.split(':')[1]]+=1
print('major timepoint calls by aa',dict(c))
