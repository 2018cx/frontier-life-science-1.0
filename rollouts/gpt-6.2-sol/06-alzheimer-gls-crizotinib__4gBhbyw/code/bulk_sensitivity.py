from bulk import *
for series,fn in [('1297','gse1297.gz'),('28146','GSE28146.gz'),('84422','GSE84422.gz')]:
 if not (raw/fn).exists():continue
 m,x=read_geo(raw/fn); print(series,m.shape,x.shape, m.columns.tolist()); print('sample metadata',m.iloc[:3,:].to_string()); print('quantiles',np.nanquantile(x.iloc[:,:4],[0,.25,.5,.99,1]));
 pf='gpl96.soft' if series=='1297' else 'gpl570.soft'; mp=probe_map(pf,'Gene Symbol')
 if series=='1297':
  for c in ('braak','age','pmi','nft'):m[c]=pd.to_numeric(m[c]); x=np.log2(x.clip(lower=1)) if c=='braak' else x
  pp=mp[(mp=='GLS')&mp.index.isin(x.index)].index.tolist(); print('GLS probe medians',x.loc[pp].median(axis=1).to_dict()); ps=[]
  for probe in pp:
   m['probe']=x.loc[probe]; r=print_fit('GLS '+probe,m,'probe ~ braak + age + C(sex) + pmi','braak'); ps.append(r.pvalues['braak']);
  print('Holm across GLS probes',multipletests(ps,method='holm')[1]);
