# Recompute contrasts directly from the supplied numeric workbooks.
import math
import numpy as np
from scipy.stats import t
from openpyxl import load_workbook

def findrow(ws,label):
    return next(r for r in range(1,ws.max_row+1) if ws.cell(r,1).value==label)+2

def vals(ws, row, cols):
    return np.array([ws.cell(row,col).value for col in cols],dtype=float)

def contrast(name,a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    ma,mb=a.mean(),b.mean(); sd1,sd2=a.std(ddof=1),b.std(ddof=1)
    se=math.sqrt(sd1*sd1/len(a)+sd2*sd2/len(b))
    df=(sd1*sd1/len(a)+sd2*sd2/len(b))**2/((sd1*sd1/len(a))**2/(len(a)-1)+(sd2*sd2/len(b))**2/(len(b)-1))
    crit=t.ppf(.975,df)
    diff=mb-ma
    print(f'{name}\tA={ma:.6g}+/-{sd1:.6g} (n={len(a)})\tB={mb:.6g}+/-{sd2:.6g} (n={len(b)})\tB-A={diff:.6g}\t95%CI=[{diff-crit*se:.6g},{diff+crit*se:.6g}]\tratio={mb/ma:.6g}')

wa=load_workbook('/app/analysis/data/A.xlsx',data_only=True)
# Figure 1L: 786-O EV cols 2:4; HIF-2alpha WT cols 5:7. Row 7 control; rows 8-11 sgRNA.
ws=wa['Figure 1']
contrast('Fig1L 786-O sgCtrl HIF2WT vs EV',vals(ws,8,[2,3,4]),vals(ws,8,[5,6,7]))
for rn,label in [(9,'THOC2 sg1'),(10,'THOC2 sg2'),(11,'ALYREF sg1'),(12,'ALYREF sg2')]:
    contrast('Fig1L 786-O '+label+' HIF2WT vs EV',vals(ws,rn,[2,3,4]),vals(ws,rn,[5,6,7]))
# Figure 3H/I/J: EV cols 2:4; SOCS3+GFP cols 8:10; SOCS3+HIF2 cols 11:13.
ws=wa['Figure 3']
for title,panel in [('Figure 3H','3H'),('Figure 3I','3I'),('Figure 3J','3J')]:
    rn=findrow(ws,title)
    ev=vals(ws,rn,[2,3,4]); vc=vals(ws,rn,[8,9,10]); h2=vals(ws,rn,[11,12,13])
    contrast('Fig'+panel+' SOCS3+GFP vs EV',ev,vc)
    contrast('Fig'+panel+' SOCS3+HIF2 vs SOCS3+GFP',vc,h2)
# Figure 6I: SOCS3+GFP row 11 vs SOCS3+HIF2 row12 for 5 sgRNA columns, n=3 each.
ws=wa['FIgure 6']
for idx,label in enumerate(['sgCtrl','sg3','sg5','sg8','sg9']):
    cols=[2+3*idx,3+3*idx,4+3*idx]
    contrast('Fig6I '+label+' SOCS3+HIF2 vs SOCS3+GFP',vals(ws,11,cols),vals(ws,12,cols))
# Human T-cell assay B Fig S2B: normoxia/hypoxia DMSO vs belzutifan for NDRG1 and GLUT1, n=3.
wb=load_workbook('/app/analysis/data/B.xlsx',data_only=True)
ws=wb['Fig S2B']
for marker,row in [('NDRG1',2),('GLUT1',2)]:
    # NDRG1 starts col 7; GLUT1 col 10; only 3 entries each
    c=8 if marker=='NDRG1' else 11
    cols=[c,c+1,c+2]
    for env,dm,be in [('Normoxia',2,3),('Hypoxia',5,6)]:
        contrast(f'B FigS2B {env} {marker} belzutifan vs DMSO',vals(ws,dm,cols),vals(ws,be,cols))
