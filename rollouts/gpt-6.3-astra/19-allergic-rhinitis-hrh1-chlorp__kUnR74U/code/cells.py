import glob,os,pandas as pd,numpy as np,scipy.io as io,gzip
files=glob.glob('alt*features*');a,b=[pd.read_csv(f,sep='\t',header=None) for f in files];assert a.equals(b);print('identical features',a.shape)
sets=dict(EC='VWF PECAM1 CLDN5 EMCN CDH5 KDR ESAM RAMP2',Epi='EPCAM KRT8 KRT18 KRT19 KRT5 KRT14',Imm='PTPRC LST1 CD3D CD79A TYROBP',Mast='TPSAB1 TPSB2 CPA3 MS4A2 KIT',Fib='COL1A1 COL1A2 DCN LUM',Neuron='SNAP25 PRPH SCN10A TUBB3 RBFOX3')
genes='HRH1 HRH2 HRH3 HRH4 HDC'.split()+(' '.join(sets.values())).split();sel=[a.index[a[1]==g][0] for g in genes];print(a.iloc[sel[:5]])
rows=[]
for i in range(8):
 fs=glob.glob('*GSM814931'+str(i)+'*mtx.gz');cache='lane'+str(i)+'.csv'
 if not fs:continue
 if not os.path.exists(cache):
  with gzip.open(fs[0]) as f:x=io.mmread(f).tocsr()
  assert x.shape[0]==len(a);v=pd.DataFrame(x[sel].toarray().T,columns=genes);v['umi']=x.sum(0).A1;v.to_csv(cache,index=False)
 v=pd.read_csv(cache);v['donor']=['AR1','AR2','CON1','CON2'][i//2];v['lane']=i;rows.append(v)
x=pd.concat(rows,ignore_index=True);print(x.groupby('lane').HRH1.agg(['size','sum']));x=x.loc[x.umi>=500].copy();
for k,g in sets.items():x[k]=(x[g.split()]>0).sum(axis=1)
x['group']='Other';x.loc[x.Epi>=2,'group']='Epi';x.loc[x.Fib>=2,'group']='Fib';x.loc[x.Imm>=2,'group']='Imm';x.loc[x.Mast>=2,'group']='Mast';x.loc[x.EC>=2,'group']='EC';x.loc[(x.EC>=2)&((x.Epi>=2)|(x.Imm>=2)|(x.Fib>=2)),'group']='Mixed';x['pos']=x.HRH1>0;print(x.groupby('group')[['pos','HRH1','HRH2','HRH3','HRH4','HDC','umi']].sum().assign(n=x.groupby('group').size()));print(x.groupby(['donor','group']).pos.agg(['size','sum']).to_string());print('strict EC',x[(x.group=='EC')&(x.EC>=3)].groupby('donor').pos.agg(['size','sum']));print('neuron markers',sum(x.Neuron>=2));print('HDC mast',x[x.group=='Mast'].groupby('donor').HDC.agg(['size','sum']))
