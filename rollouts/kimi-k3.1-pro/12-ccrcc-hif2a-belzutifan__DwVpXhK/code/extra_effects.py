import json
import numpy as np
from scipy import stats
from openpyxl import load_workbook
root='/app/analysis/'
pt=__import__('pathlib').Path(root)
wb=load_workbook(root+'JCI201639.sdval.xlsx',data_only=True)
ws=wb['Supplement Figure 4']
c=np.array([ws.cell(20,col).value for col in range(2,5)])
result={}
for name,cols in [('Ruxo 2 uM',range(5,8)),('Ruxo 5 uM',range(8,11)),('PT2977 2 uM',range(11,14))]:
 x=np.array([ws.cell(20,col).value for col in cols])
 p=stats.ttest_ind(x,c,equal_var=False)
 result[name]={'control':c.tolist(),'test':x.tolist(),'control_mean':float(c.mean()),'test_mean':float(x.mean()),'percent_change':float(100*(x.mean()/c.mean()-1)),'welch_p':float(p.pvalue)}
ws=wb['Supplement Figure 3']
for week in range(7,16):
    ev=np.array([ws.cell(week,col).value for col in range(2,9)])
    so=np.array([ws.cell(week,col).value for col in range(9,16)])
    p=stats.ttest_ind(so,ev,equal_var=False)
    result[f'tumor_{ws.cell(week,1).value}']={'EV':ev.tolist(),'SOCS3_OE':so.tolist(),
      'EV_mean':float(ev.mean()),'EV_SD':float(ev.std(ddof=1)),
      'SOCS3_OE_mean':float(so.mean()),'SOCS3_OE_SD':float(so.std(ddof=1)),
      'EV_median':float(np.median(ev)),'SOCS3_OE_median':float(np.median(so)),
      'mean_percent_change':float(100*(so.mean()/ev.mean()-1)),
      'median_percent_change':float(100*(np.median(so)/np.median(ev)-1)),
      'welch_p':float(p.pvalue)}
w=load_workbook(root+'JCI204613.sdval.xlsx',data_only=True)['Fig S3C']
for rows,label in [(range(2,7),'normoxia'),(range(10,15),'hypoxia')]:
 c=np.array([w.cell(r,3).value for r in rows]);b=np.array([w.cell(r,5).value for r in rows])
 result['viability_'+label]={'control_mean':float(c.mean()),'belzutifan_mean':float(b.mean()),'paired_delta':float(np.mean(b-c)),'paired_p':float(stats.ttest_rel(b,c).pvalue),'control_values':c.tolist(),'belzutifan_values':b.tolist()}
# The paired columns have consistent last-valid week throughout the W3-W11 grid.
ws=wb['Supplement Figure 3']
ev=[];so=[]
for ec,sc in zip(range(2,9),range(9,16)):
    er=next(r for r in range(15,6,-1) if ws.cell(r,ec).value is not None)
    sr=next(r for r in range(15,6,-1) if ws.cell(r,sc).value is not None)
    ev.append(ws.cell(er,ec).value);so.append(ws.cell(sr,sc).value)
result['tumor_last_valid_W11_paired']={'EV':ev,'SOCS3_OE':so,
    'paired_delta_mean':float(np.mean(np.asarray(so)-ev)),
    'paired_p':float(stats.ttest_rel(so,ev).pvalue),
    'EV_mean':float(np.mean(ev)), 'SOCS3_OE_mean':float(np.mean(so))}
print(json.dumps(result,indent=2))
open(root+'extra_effects.json','w').write(json.dumps(result,indent=2))
