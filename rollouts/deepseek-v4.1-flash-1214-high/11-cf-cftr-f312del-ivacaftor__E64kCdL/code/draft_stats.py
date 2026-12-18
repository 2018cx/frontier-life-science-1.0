import openpyxl, numpy as np
from scipy import stats
p='/app/analysis/data/jci.insight.148841.sdd1.xlsx'
w=openpyxl.load_workbook(p,data_only=False,read_only=True)
def raw(sn,r,c1,c2):
 s=w[sn]
 return np.array([s.cell(r,c).value for c in range(c1,c2+1) if isinstance(s.cell(r,c).value,(int,float))],float)
def desc(x):
 x=np.asarray(x); return dict(n=len(x),mean=x.mean(),sd=x.std(ddof=1),sem=stats.sem(x))
def welch(x,y):
 x,y=map(np.asarray,(x,y)); d=x.mean()-y.mean(); vx=x.var(ddof=1)/len(x); vy=y.var(ddof=1)/len(y); se=(vx+vy)**.5; df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1)); q=stats.t.ppf(.975,df)
 return dict(diff=d,se=se,ci=(d-q*se,d+q*se),t=d/se,df=df,p=2*stats.t.sf(abs(d/se),df))
# fig2
for lab,r in [('F312/F508',7),('F508/WT',7),('WT/WT',7)]: pass
x1=raw('Source Data for Figure 2',7,2,2); x2=raw('Source Data for Figure 2',7,4,4); x3=raw('Source Data for Figure 2',7,6,6)
# pb data in col B only, not B last wrong
A=raw('Source Data for Figure 2',7,2,2) # only value row7! because columns have vertical group, not horizontal
# correct ranges vertical
A=np.array([w['Source Data for Figure 2'].cell(r,2).value for r in range(7,10)],float)
B=np.array([w['Source Data for Figure 2'].cell(r,4).value for r in range(7,10)],float)
C=np.array([w['Source Data for Figure 2'].cell(r,6).value for r in range(7,19)],float)
print('FIG2',desc(A),desc(B),desc(C),welch(A,C),welch(A,B))
# fig4
for name,r1,r2,sheet in [('amp',6,7,'Source Data for Figure 4'),('Po',15,16,'Source Data for Figure 4'),('MBD',24,25,'Source Data for Figure 4'),('IBI',33,34,'Source Data for Figure 4')]:
 wt=raw(sheet,r1,2,9); mut=raw(sheet,r2,2,9)
 print('FIG4',name,desc(wt),desc(mut),'ratio',mut.mean()/wt.mean(),welch(mut,wt))
# fig5
sn='Source Data for Figure 5'
for name,start in [('amp',6),('Po',18)]:
 groups=[raw(sn,start+i,2,9) for i in range(5)]
 print('FIG5',name,[desc(x) for x in groups], 'anova',stats.f_oneway(*groups))
 print('high-control',welch(groups[-1],groups[0]),'1uM-control',welch(groups[3],groups[0]))
 # trend dose categories excluding control
 y=np.concatenate(groups[1:]); logd=np.repeat(np.arange(1,5),list(map(len,groups[1:])))
 print('trend',stats.linregress(logd,y), 'spearman',stats.spearmanr(logd,y))
# fig6a
sn='Source Data for Figure 6A'
for name,r1,r2 in [('transient',6,8),('stable',22,21)]:
 x=raw(sn,r1,2,4);y=raw(sn,r2,2,4)
 print('FIG6a',name,desc(x),desc(y),welch(x,y))
# stable clone differences
print('mat all')
for rr in [6,7,8,21,22,23]: print(rr,desc(raw(sn,rr,2,4)))
# fig6b functional
sn='Source Data for Figure 6B'
c1=np.array([w[sn].cell(r,3).value for r in range(57,69)],float)
c2=np.array([w[sn].cell(r,2).value for r in range(70,74)],float)
wt=np.array([w[sn].cell(r,2).value for r in range(84,87)],float)
print('FUN c1',desc(c1),'c2',desc(c2),'wt',desc(wt),c1.mean()/wt.mean(),c2.mean()/wt.mean(),welch(c1,wt),welch(c2,wt))
# fig7 peak ratios
sn='Source Data for Figure 7'; s=w[sn]
# columns group mean: B, E,H,K,N,Q
for nm,col in [('c1',2),('c2',5),('g551c4',8),('g551c5',11),('wt',14),('f508c',17)]:
 vals=np.array([s.cell(r,col).value for r in range(6,12)],float)
 print('FIG7',nm,vals,'peak',vals.max(),'ratio',vals.max()/156.5067)
