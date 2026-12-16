from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
D=Path('/app/data/raw'); T=Path('/app/analysis/tables')
m=pd.read_csv(D/'model.csv'); m=m[m.OncotreePrimaryDisease.eq('Invasive Breast Carcinoma') & m.EngineeredModel.isna() & m.CCLEName.notna()].copy().set_index('CCLEName'); 
for k in ['esr1','rb1','rb1cna','mtap','mtapcna','rb1prot']:
 a=pd.read_json(D/f'ccle_{k}.json').set_index('sampleId');m[k]=a.value
z=pd.read_json(D/'ccle_rb1mut.json'); crip=['Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Splice_Site','Translation_Start_Site']; m['RB1_trunc']=m.index.isin(z[z.mutationType.isin(crip)].sampleId)
f=m.ModelSubtypeFeatures.fillna('');m['ERpos']=f.str.contains(r'\bER\+|\bER,',regex=True);m['ERneg']=f.str.contains(r'\bTNBC\b|\bER-',regex=True);m['ERrna']=m.esr1>=2
m['RB_stringent']=((m.rb1cna==-2)&(m.rb1<2))|(m.RB1_trunc&(m.rb1<2));m['RB_broad']=(m.rb1cna==-2)|m.RB1_trunc|(m.rb1<2);m['RB_preserved']=(m.rb1cna>=-1)&(m.rb1>=2)&~m.RB1_trunc
ge=pd.read_csv(T/'depmap_ge_sparse.csv').set_index('ModelID').add_prefix('ge_');m=m.join(ge,on='ModelID');m=m.sort_values('ModelID'); m=m.loc[~(m.PatientID.notna()&m.PatientID.duplicated())];
cols=['ModelID','CellLineName','ModelSubtypeFeatures','esr1','rb1','rb1cna','RB1_trunc','rb1prot','mtap','mtapcna','ERpos','ERneg','ERrna','RB_stringent','RB_broad','RB_preserved',*ge.columns];m[cols].to_csv(T/'ccle_breast.csv');print('total cohort / available PRMT5 / RB DNA and RNA / all three',len(m),m.ge_PRMT5.notna().sum(),(m.rb1cna.notna()&m.rb1.notna()).sum(),(m.rb1cna.notna()&m.rb1.notna()&m.ge_PRMT5.notna()).sum());
for e in ['ERpos','ERrna','ERneg']:
 print(e,'RB candidates among status-annotated cohort',m.loc[m[e]&m.RB_broad,cols[:10]+['RB_stringent','ge_PRMT5']].round(3).to_string(index=False));
 for r in ['RB_stringent','RB_broad']:
  for mtapfilter in [False,True]:
   d=m[m[e]&((m.mtap>=1) if mtapfilter else True)]; a=d[d[r]];b=d[d.RB_preserved];print(e,r,'MTAP RNA>=1' if mtapfilter else 'all MTAP','case/control screened:',a.loc[a.ge_PRMT5.notna(),'CellLineName'].tolist(),b.loc[b.ge_PRMT5.notna(),'CellLineName'].tolist())
   for g in ['ge_PRMT5','ge_WDR77','ge_EEF2','ge_RPA3','ge_RPL5']:
    x=a[g].dropna().to_numpy();y=b[g].dropna().to_numpy(); print(g,len(x),len(y),np.round([x.mean() if len(x) else np.nan,y.mean() if len(y) else np.nan],4),end='; ')
    if len(x)>=2 and len(y)>=2:
     xy=np.r_[x,y]; obs=abs(x.mean()-y.mean()); v=[]
     for idx in combinations(range(len(xy)),len(x)):
      s=xy[list(idx)].sum();v.append(abs(s/len(x)-(xy.sum()-s)/len(y))>=obs-1e-12)
     print('permutation p=',round(np.mean(v),4),end='; ')
   print()
print('ER+ RB-preserved lines, with screens');print(m.loc[m.ERpos&m.RB_preserved&m.ge_PRMT5.notna(),['CellLineName','rb1','mtap','mtapcna','ge_PRMT5','ge_WDR77']].round(3).to_string(index=False))
