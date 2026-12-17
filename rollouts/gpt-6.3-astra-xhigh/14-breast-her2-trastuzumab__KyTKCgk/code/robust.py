from dependency import *
lines=cn();data=[]
for lib in ['Avana','KY']:
 v=pd.read_table(O/(lib+'_local_model.tsv'),index_col=0);cols=v.columns.intersection(lines.index);t=v.loc[v.symbol=='ERBB2',cols].T
 a=pd.read_table(O/(lib+'_tested.tsv'),index_col=0);print(lib,'target missing',t.isna().sum().sum());
 per=[]
 for i in t.columns:
  tmp=a.copy();tmp['one']=t[i]-a.matched;tmp['loo']=t.drop(columns=i).median(axis=1)-a.matched;z=group(tmp);per.append([compare(z,'one',details=False),compare(z,'loo',details=False)])
 print('one and without-one',np.round(per,3));print('LOO range',np.min(per,axis=0),np.max(per,axis=0))
 gene=v[cols].groupby(v.symbol).median().T;z=group(gene.join(lines));print('raw LFC delta rank',pd.Series({k:compare(z,k,details=False) for k in gene.columns}).sort_values().round(3).to_dict());data.append(a)
vs=pd.concat(data);m=vs.groupby(level=0).median(numeric_only=True).join(lines[['CellLineName','PatientID']]);z=group(m)
for cutoff in [1.5,2,3,4,6]:compare(z,'excess','relative',cutoff)
print('amplified controls',z[z.relative>=2][['target','matched','excess','relative']]);print('models overlap',len(set(data[0].index)&set(data[1].index)));print('donors overlap',len(set(data[0].PatientID)&set(data[1].PatientID)))
