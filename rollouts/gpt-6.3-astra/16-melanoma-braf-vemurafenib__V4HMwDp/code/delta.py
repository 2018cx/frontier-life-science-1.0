import pandas as p
for f in ['20051','24862','99898']:
 t=p.read_csv(f+'.csv',index_col=0);d={}
 for n in t.index:
  if 'PLX' in n:d[n]=t.loc[n]-t.loc[n.split('_PLX')[0]+'_DMSO']
  if 'vemurafenib' in n:d[n]=t.loc[n]-t.loc[n.replace('EDT','PRE').replace('PROG','PRE')]
 x=p.DataFrame(d).T
 if f=='24862':x=x.groupby(x.index.str[:-6]).mean()
 print(x.round(3))
