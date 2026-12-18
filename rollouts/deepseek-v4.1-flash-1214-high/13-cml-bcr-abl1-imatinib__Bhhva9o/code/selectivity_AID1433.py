import pandas as pd,numpy as np,json
p='analysis/sources/pubchem_AID1433_imatinib.csv'
d=pd.read_csv(p,skiprows=[1,2,3])
d['compound']=d['Panel Name'].str.replace(' Inhibition Activity','',regex=False)
d=d.sort_values('Kd')
abl=float(d.loc[d.compound=='ABL1','Kd'].iloc[0])
vals=d.Kd.astype(float)
out={'n_constructs':len(d),'n_with_Kd':int(vals.notna().sum()),'active_outcomes':int((d.PUBCHEM_ACTIVITY_OUTCOME=='Active').sum()),'inactive_outcomes':int((d.PUBCHEM_ACTIVITY_OUTCOME=='Inactive').sum()),'Kd_uM':{'min':float(vals.min()),'q1_median_q3':[float(x) for x in vals.quantile([.25,.5,.75])],'max':float(vals.max())},'ABL1_Kd_uM':abl,'tight_than_ABL1_times':{'min':float(abl/vals.min()),'ratio_to_median':float(vals.median()/abl)},'constructs_within_3fold_ABL1':d.loc[vals<=3*abl,['compound','Kd']].to_dict('records'),'constructs_Kd_le_1uM':int((vals<=1).sum()),'constructs_Kd_gt_3uM':int((vals>3).sum()),'rank_ABL1_among_38':int((vals<abl).sum()+1),'all':d[['compound','Kd','PUBCHEM_ACTIVITY_OUTCOME']].to_dict('records')}
print(json.dumps(out,indent=2))
