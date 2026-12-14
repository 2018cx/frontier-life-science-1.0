import duckdb,os
con=duckdb.connect('/app/analysis/clinicaltrials.duckdb',read_only=True)
ids=['NCT00102440','NCT00174915','NCT02579096','NCT01451645','NCT01988402','NCT00175019']
out='/app/analysis/trials_selected'; os.makedirs(out,exist_ok=True)
for nct in ids:
 print('\n###',nct,flush=True)
 d=out+'/'+nct; os.makedirs(d,exist_ok=True)
 for t in ['studies','designs','design_groups','design_group_interventions','interventions','outcomes','result_groups','outcome_measurements','outcome_counts','baseline_measurements','baseline_counts']:
  df=con.execute(f'select * from {t} where nct_id=? order by 1',[nct]).fetchdf(); df.to_csv(f'{d}/{t}.csv',index=False); print(t,df.shape,flush=True)
 print(con.execute('select nct_id,brief_title,official_title,overall_status,enrollment,results_first_posted_date from studies where nct_id=?',[nct]).fetchdf().to_string(index=False),flush=True)
 print(con.execute('select id,outcome_type,title,time_frame,units,param_type,dispersion_type from outcomes where nct_id=? order by id',[nct]).fetchdf().to_string(index=False,max_colwidth=120),flush=True)
