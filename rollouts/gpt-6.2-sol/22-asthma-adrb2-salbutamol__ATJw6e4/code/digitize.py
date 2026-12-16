from pathlib import Path
import pymupdf as pdf, numpy as np, csv, re
p=Path('data/raw'); rows=[]
def put(panel,context,label,val,unit):
 print(panel,context,label,f'{val:.5g}',unit);rows.append([panel,context,label,val,unit])
d=pdf.open(p/'fig_24711681_43418154.pdf')
for page,fig,ctx,pairs in [(135,'3.24','healthy asm',[(30,31),(149,150),(112,113),(75,76)]),(136,'3.26','healthy asm TNF + IFNg',[(30,31),(149,150),(112,113),(75,76)]),(139,'3.32','severe asthma asm' ,[(87,88),(198,199),(None,None),(None,None),(26,27)])]:
 page=d[page]; paths=page.get_drawings(); ws=page.get_text('words'); ywords={int(w[4]):(w[1]+w[3])/2 for w in ws if w[4] in ['0','20','40','60','80','100'] and (165<w[0]<201 or w[4]=='100' and 160<w[0]<201) and 85<w[1]<225};
 # Use first (upper) graph's tick-label centers; exclude stray x-axis labels by x.
 ws=[w for w in ws if w[4] in ['0','20','40','60','80','100'] and w[2]<202 and w[0]>159 and 85<w[1]<225];
 xright=max(w[2] for w in ws if w[4]=='100'); ywords={int(w[4]):(w[1]+w[3])/2 for w in ws if abs(w[2]-xright)<.4}; assert len(ywords)==6, ywords
 fit=np.polyfit(list(ywords.values()),list(ywords),1); print('calibration',fig,{v:round(y,2) for v,y in ywords.items()},fit)
 centers=[]
 for ix,(a,b) in enumerate(pairs):
  if a is None: centers.append(float('nan')); continue
  ys=[v.y for j in [a,b] for v in paths[j]['items'][0][1:]]; y=(min(ys)+max(ys))/2; val=np.polyval(fit,y); centers.append(val); put(fig,ctx,('ALB','Basal','Cytokine','Cytokine + ALB','Forskolin')[ix],val,'% contraction by 8 h')
 print('basal minus ALB',round(centers[1]-centers[0],2));
 if len(centers)==4: print('cytokine minus cytokine+ALB',round(centers[2]-centers[3],2))
pg=d[219]; paths=pg.get_drawings()
for ctx,axis,bars in [('healthy',17,[14,10,5]),('severe asthma',47,[45,41,36])]:
 # Calibrate with printed 0, 4, 8, 12, 16, 20 nM labels.
 # Filled bar interior (path has a centered 2.08-point outline); recover the central baseline from ticks.
 ws=[w for w in pg.get_text('words') if w[4] in ['0','4','8','12','16','20'] and w[2]<155 and (95<w[1]<249 if axis==17 else 330<w[1]<482)]; assert len(ws)==6,ws
 scale=abs(np.polyfit([(w[1]+w[3])/2 for w in ws],[int(w[4]) for w in ws],1)[0]); values=[]
 for group,i in zip(['untransduced','empty vector','ADRB2'],bars):
  if i==45: continue
  r=paths[i]['rect']; val=r.height*scale; values.append(val); put('5.20',ctx,group+' + ALB',val,'nM cAMP')
 print('gain vs empty vector',round(values[-1]/values[-2],2))
 if ctx=='severe asthma':
  for g,i in [('untransduced',43),('empty vector',39),('ADRB2',34)]: put('5.20',ctx,g+' + forskolin',paths[i]['rect'].height*scale,'nM cAMP')
q=pdf.open(p/'fig_7716779_14364872.pdf'); paths=q[44].get_drawings(); 
# The visible major ticks for panel A are -?; calibrate directly from the printed 0 and 100 labels at the left of the panel.
w=[z for z in q[44].get_text('words') if z[4] in ['0','100'] and z[2]<137 and 100<z[1]<210]; assert len(w)==2,w
fit=np.polyfit([(z[1]+z[3])/2 for z in w],[int(z[4]) for z in w],1); print('wire axis',[(z[4],(z[1]+z[3])/2) for z in w],fit)
for condition,i in [('EC95',210),('EC75',211),('EC50',212),('EC25',213)]:
 path=paths[i]['items']; y=path[-1][-1].y;put('S39A',condition,'approximate response near upper end of fitted curve',np.polyval(fit,y),'% relaxation')
pg=q[45]; paths=pg.get_drawings(); ws=pg.get_text('words')
ylabels=[w for w in ws if 115<w[0]<123 and w[2]<125 and 120<w[1]<220 and w[4] in ['0','20','40','60','80','100','120']]; xlabels=[w for w in ws if 123<w[0]<249 and 228<w[1]<230 and w[4] in [str(i) for i in range(-6,4)]]
yfit=np.polyfit([(w[1]+w[3])/2 for w in ylabels],[int(w[4]) for w in ylabels],1); xfit=np.polyfit([(w[0]+w[2])/2 for w in xlabels],[int(w[4]) for w in xlabels],1)
for name,i in [('salbutamol',7),('niclosamide',8),('compound 4',9)]:
 pts=np.array([(seg[-1].x,seg[-1].y) for seg in paths[i]['items']]); x=10**np.polyval(xfit,pts[:,0]); y=np.polyval(yfit,pts[:,1]); halfway=(y[-1]+y[0])/2
 halfx=np.interp(halfway,np.maximum.accumulate(y),x)
 put('S40A',name,'plotted high-concentration response',y[-1],'% theophylline relaxation'); put('S40A',name,'approximate half of the curve response span',halfx,'uM'); put('S40A',name,'approximate concentration at 50% of theophylline benchmark',np.interp(50,np.maximum.accumulate(y),x),'uM')
q=pdf.open(p/'fig_32984445_66622197.pdf'); text='\n'.join(z.get_text() for z in q); items={}
for start,end,name in [('Salbutamol','Sy nephrine','salbutamol'),('Epinephrine','Isoproterenol hy drochloride','epinephrine'),('Isoproterenol hy drochloride','Fenoterol hy drobromide','isoproterenol')]:
 s=text[text.index(start):text.index(end,text.index(start)+len(start))]; m=re.findall(r'([\d.]+)\s*±\s*([\d.]+)\s*\(\s*([\d.]+)\s*±\s*([\d.]+)\s*\)',s); assert len(m)>=4,(name,m); z=np.array(m[:4],float);items[name]=z
 for assay,(ec,es,ef,efs) in zip(['ADRB1 screen','ADRB1 confirmation','ADRB2 HEK293 confirmation','ADRB3 confirmation'],z):
  put('S1',name,assay,ec,'µM EC50'); print('reported spreads and efficacy',es,ef,efs)
 print('ADRB1/ADRB2 confirmation point ratio',round(z[1,0]/z[2,0],2));
print('salbutamol beta1 between formats ratio',round(items['salbutamol'][1,0]/items['salbutamol'][0,0],2))
with open('analysis/tables/primary_figure_table_measurements.csv','w') as f:
 w=csv.writer(f);w.writerow(['panel','context','label','value','unit']);w.writerows(rows)
