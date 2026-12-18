import tarfile,gzip,pandas as pd,numpy as np
t=tarfile.open('/app/analysis/raw/GSE159272_RAW.tar')
frames=[]
for m in t.getmembers():
 b=gzip.decompress(t.extractfile(m).read()).decode()
 rows=[]
 for l in b.splitlines():
  p=l.split('\t')
  if len(p)>=10: rows.append((p[6],int(p[9])))
 d=pd.DataFrame(rows,columns=['Gene','count']).groupby('Gene')['count'].sum()
 d.name=m.name.split('_')[0]
 frames.append(d)
x=pd.concat(frames,axis=1)
# layout: infected n1,n2,n3 then mock p1,p2,p3 based on earlier names
print(x.columns.tolist(),x.shape)
print('libs',x.sum().to_dict())
# cpm normalized
cpm=x.div(x.sum())*1e6
# ratios and ranks
for mode,cols in [('mean_mock/infected',['GSM4824582','GSM4824583','GSM4824584'])]:
 pass
inf=['GSM4824579','GSM4824580','GSM4824581']; mock=['GSM4824582','GSM4824583','GSM4824584']
# log2 mock/inf; positive = shRNA enriched in infected cells (suppressor of infection / antiviral target? Wait screen was infected cells vs mock: enriched shRNAs in infected upon infection, meaning knockout increases survival?)
for label,cols_a,cols_b in [('infected_vs_mock',inf,mock),('mock_vs_infected',mock,inf)]:
 e=np.log2((cpm[cols_a].mean(axis=1)+.5)/(cpm[cols_b].mean(axis=1)+.5))
 print('\n',label)
 for g in ['AAK1','ACE2','TMPRSS2','VPS35','IFITM1','IFITM3']:
  if g in cpm.index:
   val=e[g]; rr=e.rank(); rp=rr[g]/len(e); pct=(abs(e)>=abs(val)).mean()
   print(g,'log2FC',round(val,3),'rank',int(rr[g]),'of',len(e),'rank_pct',round(rp,4),'rank_abs',round(pct,4))
print('top pos',e.nlargest(15).to_dict()); print('top neg',e.nsmallest(15).to_dict())
