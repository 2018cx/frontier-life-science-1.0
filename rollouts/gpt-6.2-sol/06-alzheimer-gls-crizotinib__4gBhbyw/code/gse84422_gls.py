from bulk import *
# This targeted read consumes only metadata and fully available probe rows.
p=raw/'GSE84422.gz';p=p if p.exists() else p.with_suffix('.gz.tmp')
want=['203157_s_at','203158_s_at','203159_at']
with gzip.open(p,'rt',encoding='utf8',errors='replace') as f:
 meta={}
 for ln in f:
  if ln.startswith('!series_matrix_table_begin'):break
  if ln.startswith('!Sample_characteristics_ch1'):
   vals=next(csv.reader([ln],delimiter='\t'))[1:]; k=vals[0].split(': ',1)[0].lower(); meta[k]=[a.partition(': ')[2] for a in vals]
 ids=next(csv.reader([next(f)],delimiter='\t'))[1:]; d=pd.DataFrame(meta,index=ids); got={}
 for line in f:
  k=line.split('\t',1)[0].strip('"');
  if k in want:got[k]=pd.to_numeric(pd.Series(next(csv.reader([line],delimiter='\t'))[1:],index=ids),errors='coerce')
  if set(got)==set(want):break
assert len(got)==3
m=d.rename(columns={'subject id':'donor','brain region':'region','braak neurofibrillary tangle score':'braak','postmortem interval minutes':'pmi','clinical dementia rating':'cdr'}).join(pd.DataFrame(got));
for a in ['braak','age','pmi','ph','cdr']:m[a]=pd.to_numeric(m[a],errors='coerce')
print('GPL570 targeted matrix',m.shape,'donors',m.donor.nunique(),'regions',m.groupby('region').size().to_dict(),'regional Braak groups',m.braak.value_counts(dropna=False).sort_index().to_dict()); print('duplicate donor-region combos',int(m.duplicated(['donor','region']).sum())); print('categories',m['neuropathological category'].value_counts().to_dict()); print('probe medians',m[want].median().to_dict())
for a in ['sex','donor','region','braak','age','pmi','ph']:m[a]=m[a].replace('',np.nan)
m=m.dropna(subset=['sex','donor','region','braak','age','pmi','ph']);m.to_csv(tab/'gse84422_gls.tsv',sep='\t')
m=m[m.braak.between(0,6)].copy(); print('valid stage samples',len(m),'donors',m.donor.nunique()); m.to_csv(tab/'gse84422_gls.tsv',sep='\t')
pv=[]
for k in want:
 m['y']=m[k]; r=print_fit(k+' donor-cluster GLS Braak',m,'y ~ braak + age + C(sex) + pmi + ph + C(region)','braak','donor');pv.append(r.pvalues['braak']);
print('holm',multipletests(pv,method='holm')[1]); m['y']=m['203159_at'];r=print_fit('highest CA1 probe ordinal sensitivity no ph',m,'y ~ braak + age + C(sex) + pmi + C(region)','braak','donor');
for k,g in m.groupby('region'):
 if len(g)>=18 and g.braak.nunique()>=3:
  print_fit(k+' overall GLS Braak',g,'y ~ braak + age + C(sex) + pmi + ph','braak')
