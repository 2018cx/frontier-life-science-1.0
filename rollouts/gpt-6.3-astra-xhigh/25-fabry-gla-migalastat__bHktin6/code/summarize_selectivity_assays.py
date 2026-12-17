from pathlib import Path
import csv,json
root=Path('/app/analysis/raw'); out=Path('/app/analysis/results')
methods={
1467:('GLA / CAA29232.1','12 nM enzyme; 4-MU alpha-D-galactopyranoside; pH 4.5; fluorogenic qHTS'),
2100:('GAA / NP_000143.2','4 nM recombinant enzyme; glycogen; glucose-oxidase/Amplex Red readout; pH 5.0'),
2101:('GBA1 N370S / BAA02545.1','human spleen homogenate; 4-MU beta-D-glucopyranoside; pH 5.0'),
2107:('GLA / CAA29232.1','human spleen homogenate; 4-MU alpha-D-galactopyranoside; pH 5.0'),
2108:('GLA / CAA29232.1','human spleen homogenate; 4-MU alpha-D-galactopyranoside; pH 5.0; confirmation'),
2109:('GLA / CAA29232.1','purified target in metadata; protocol text says alpha-glucosidase; pH 5.0; ambiguous'),
2112:('GAA / NP_000143.2','human spleen homogenate; 4-MU alpha-D-glucopyranoside; pH 5.0'),
2113:('GAA / NP_000143.2','human spleen homogenate; 4-MU alpha-D-glucopyranoside; pH 5.0; confirmation'),
2115:('GAA / NP_000143.2','purified enzyme; 4-MU alpha-D-glucopyranoside; pH 5.0; confirmation'),
}
rows=[]
for aid,(target,condition) in methods.items():
    raw=list(csv.DictReader(open(root/f'pubchem_AID{aid}_CID176077.csv')))
    r=next(x for x in raw if x.get('PUBCHEM_CID')=='176077')
    relevant=[]
    for col,val in r.items():
        if not col.startswith('Activity at ') or not val:continue
        concentration=col[len('Activity at '):].split(' uM')[0]
        relevant.append((float(concentration),float(val)))
    relevant.sort()
    rows.append({'AID':aid,'source':'NCGC','target':target,'assay_condition':condition,
      'reported_outcome_label':r.get('PUBCHEM_ACTIVITY_OUTCOME'),'reported_potency_AC50_uM':r.get('Potency'),
      'reported_efficacy_percent':r.get('Efficacy'),'curve_description':r.get('Curve_Description'),
      'fit_R2':r.get('Fit_R2'),'max_response_percent':r.get('Max_Response'),
      'raw_response_points_uM_percent':'; '.join(f'{c:g}:{v:g}' for c,v in relevant),
      'raw_source_file':f'../raw/pubchem_AID{aid}_CID176077.csv'})
with open(out/'pubchem_selected_assays.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('AID,target,outcome,AC50_uM,efficacy,max_response,curve,R2')
for r in rows:
 print(r['AID'],r['target'],r['reported_outcome_label'],r['reported_potency_AC50_uM'],r['reported_efficacy_percent'],r['max_response_percent'],r['curve_description'],r['fit_R2'],sep='\t')
