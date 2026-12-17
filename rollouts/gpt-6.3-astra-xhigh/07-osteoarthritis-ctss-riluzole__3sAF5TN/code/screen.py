from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
p=Path(__file__).resolve().parent
s=pd.read_csv(p/'data/501.csv.gz',skiprows=[1,2],usecols=lambda c:c.startswith(('PUBCHEM_CID','PUBCHEM_SID','PUBCHEM_EXT_DATASOURCE_SMILES','Percent inhibition #')))
ril=Chem.MolToSmiles(Chem.SDMolSupplier(str(p/'structures/riluzole_3d.sdf'))[0]);idx=s.index[s.PUBCHEM_CID==5070];print('All',len(s),'unique CIDs',s.PUBCHEM_CID.nunique(),'riluzole rows',len(idx));assert len(idx)==1
assert Chem.MolToSmiles(Chem.MolFromSmiles(s.loc[idx[0],'PUBCHEM_EXT_DATASOURCE_SMILES']))==ril
print(s.loc[idx].iloc[:,:3].to_string(index=False))
results=[];pools=[];all_wells=[]
for n in [1,2]:
 a=s.filter(regex=f'#{n} ').copy();a.columns=[c.split(f'#{n} ')[1] for c in a.columns];signal=a['signal (FU)'];ctrl=a['control mean (FU)'];blank=a['blank mean (FU)'];delta=ctrl-blank
 a['inhibition']=100*(1-(signal-blank)/delta);a['Zprime']=1-3*(a['control standard deviation (FU)']+a['blank standard deviation (FU)'])/delta;a['deviation_in_control_SD']=(signal-ctrl)/a['control standard deviation (FU)'];
 a['cid']=s.PUBCHEM_CID;all_wells.append(a);r=a.loc[idx[0]];print('pool',n,r.round(4).to_dict());results.append(r)
 same=(a[['signal (FU)','control mean (FU)','blank mean (FU)']]==r[['signal (FU)','control mean (FU)','blank mean (FU)']]).all(axis=1);pools.append(set(s.loc[same,'PUBCHEM_CID'].dropna().astype(int)));print('pool-matched CIDs',pools[-1]);
 unique=a.drop_duplicates(['signal (FU)','control mean (FU)','blank mean (FU)']);plate=unique.loc[unique['control mean (FU)']==r['control mean (FU)'],'inhibition'];print('distinct signatures',len(unique),'plate n',len(plate),'plate median',plate.median(),'plate percentile',100*(plate<r.inhibition).mean(),'plate >=50%',(plate>=50).sum(),'all median',unique.inhibition.median(),'all >=50%',(unique.inhibition>=50).sum());s[f'inh{n}']=a.inhibition
print('intersection',pools[0]&pools[1]);print('both >=50%',((s.inh1>=50)&(s.inh2>=50)).sum());pd.DataFrame(results).to_csv(p/'results/501_riluzole.csv',index=False)

# Rows can store a given well in either slot. Deduplicate across both slots.
h=pd.concat(all_wells);cols=['signal (FU)','control mean (FU)','blank mean (FU)'];u=h.drop_duplicates(cols);print('pooled signatures',len(u),'>=50%',(u.inhibition>=50).sum());shared=[]
for row in results:
 plate=u[(u[cols[1:]]==row[cols[1:]]).all(axis=1)];match=h[(h[cols]==row[cols]).all(axis=1)];shared.append(set(match.cid));print('plate signatures',len(plate),'median',plate.inhibition.median(),'fraction below',np.mean(plate.inhibition<row.inhibition),'n>=50%',(plate.inhibition>=50).sum(),'matching rows',len(match),'CIDs',sorted(shared[-1]));
print('common CIDs',shared[0]&shared[1]);u.to_csv(p/'results/501_pools.csv',index=False)
# Compare the pools to the individual titrations as a sensitivity check. Discard all pre-fit fields.
f=pd.read_csv(p/'data/831.CSV',skiprows=[1,2],usecols=lambda c:c in ['PUBCHEM_CID','PUBCHEM_SID','PUBCHEM_EXT_DATASOURCE_SMILES'] or any(w in c for w in ['signal at','control mean','blank mean']))
print('831 coverage',len(f),f.PUBCHEM_CID.nunique(),sum(f.PUBCHEM_CID==5070),sum(f.PUBCHEM_SID==855844));print('single compound series',list(f.filter(regex='control mean')))
for i in (1,2,3):
 prefix=f'IC50 #{i} '
 if prefix+'control mean' not in f:continue
 c=f[prefix+'control mean'];b=f[prefix+'blank mean'];sig=f.filter(regex=prefix+'signal at');fraction=100*(1-(sig.sub(b,axis=0)).div(c-b,axis=0));print('curve',i, fraction.shape, fraction.notna().all(axis=1).sum());f[f'near5_{i}']=fraction.iloc[:,11:13].mean(1);f[f'low_{i}']=fraction.iloc[:,:3].median(1);f[f'high_{i}']=fraction.iloc[:,-3:].median(1)
g=f.merge(s[['PUBCHEM_SID','inh1','inh2']],on='PUBCHEM_SID');print('matched',len(g));g['mid']=g.filter(regex='^near5').mean(1);g['low']=g.filter(regex='^low_').mean(1);g['high']=g.filter(regex='^high_').mean(1);g['min_pool']=g[['inh1','inh2']].min(1);g['max_pool']=g[['inh1','inh2']].max(1);print(g[['mid','low','high','min_pool','max_pool']].describe());z=g[(g.mid>=50)&(g.low<20)&(g.high>=50)];print('titration responders',len(z),'both >=30%',sum(z.min_pool>=30),'both <=0%',sum(z.max_pool<=0));print(z[['PUBCHEM_CID','low','mid','high','inh1','inh2']].head(5).round(3).to_string(index=False));g.to_csv(p/'results/831_control.csv',index=False)
