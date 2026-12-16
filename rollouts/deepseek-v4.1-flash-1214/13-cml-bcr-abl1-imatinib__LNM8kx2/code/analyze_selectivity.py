import json,pandas as pd,numpy as np
# Direct PubChem Ambit panel
j=json.load(open('aid1433_full.json'))['PC_AssaySubmit']; rows=[]
for r in j['data']:
 x={z['tid']:next(iter(z['value'].values())) for z in r['data']}; rows.append({'panel_id':x[2],'target':x[3],'kd_uM':x[1]})
a=pd.DataFrame(rows).drop_duplicates('panel_id').sort_values('kd_uM')
abl=a[a.target=='ABL1 Inhibition Activity'].iloc[0]
res={'ambit_amid':{'n_targets':len(a),'abl1_wt_Kd_uM':float(abl.kd_uM),'rank_by_low_Kd':int((a.kd_uM<=abl.kd_uM).sum()),'within_0.1uM':int((a.kd_uM<=.1).sum()),'more_potent_than_wt_ABL1':a[a.kd_uM<abl.kd_uM][['target','kd_uM']].to_dict('records'),'within_3fold_wt_ABL1':a[a.kd_uM<=3*abl.kd_uM][['target','kd_uM']].to_dict('records'),'range_uM':[float(a.kd_uM.min()),float(a.kd_uM.max())]}}
# Fixed-concentration 299 target panel
d=pd.read_excel('anastassiadis_table3.xls',header=None); col=int((d.iloc[1]=='Imatinib').to_numpy().nonzero()[0][0]); p=d.iloc[3:,[0,col]].copy(); p.columns=['target','pct_remaining']; p['pct_remaining']=pd.to_numeric(p.pct_remaining,errors='coerce'); p=p.dropna().sort_values('pct_remaining')
res['anastassiadis']={'n_targets_with_value':len(p),'below_50pct':int((p.pct_remaining<50).sum()),'below_20pct':int((p.pct_remaining<20).sum()),'least_inhibited_10':p.tail(10).to_dict('records'),'most_inhibited_15':p.head(15).to_dict('records'),'ABL1':p[p.target=='ABL1'].iloc[0].to_dict()}
json.dump(res,open('selectivity_results.json','w'),indent=2); print(json.dumps(res,indent=2))
