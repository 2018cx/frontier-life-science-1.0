import datapond,json,os
con=datapond.connect('clinicaltrials',quiet=True)
nct='NCT02235381'
out='/app/analysis/trial'
os.makedirs(out,exist_ok=True)
for t in ['studies','conditions','designs','design_groups','design_group_interventions','interventions','outcomes','result_groups','outcome_measurements','outcome_counts','baseline_measurements','baseline_counts']:
    print('QUERY',t,flush=True)
    try:
        df=con.execute(f"select * from {t} where nct_id=?",[nct]).fetchdf()
        df.to_csv(f'{out}/{t}.csv',index=False)
        print(t,df.shape,flush=True)
        if t in ['studies','designs','outcomes','result_groups']:
            print(df.to_string(index=False)[:20000],flush=True)
    except Exception as e: print('ERROR',t,e,flush=True)
# Locate gout/allopurinol trials whose registered outcomes mention imaging, oxypurinol, or longitudinal urate.
queries={
 'gout_allopurinol_imaging': """select distinct s.nct_id,s.brief_title,o.outcome_id,o.outcome_type,o.title,o.time_frame
 from studies s join conditions c using(nct_id) join interventions i using(nct_id)
 join outcomes o using(nct_id)
 where lower(c.name) like '%gout%' and lower(i.name) like '%allopurinol%'
 and (lower(o.title) like '%ultrasound%' or lower(o.title) like '%toph%' or lower(o.title) like '%crystal%' or lower(o.description) like '%ultrasound%' or lower(o.description) like '%toph%' or lower(o.description) like '%crystal%')""",
 'oxypurinol_outcomes': """select distinct s.nct_id,s.brief_title,o.outcome_id,o.outcome_type,o.title,o.time_frame,o.description
 from studies s join outcomes o using(nct_id)
 where lower(o.title) like '%oxypurinol%' or lower(o.description) like '%oxypurinol%'""",
 'allopurinol_urate_flares': """select distinct s.nct_id,s.brief_title,o.outcome_id,o.outcome_type,o.title,o.time_frame
 from studies s join conditions c using(nct_id) join interventions i using(nct_id) join outcomes o using(nct_id)
 where lower(c.name) like '%gout%' and lower(i.name) like '%allopurinol%'
 and (lower(o.title) like '%urate%' or lower(o.title) like '%uric acid%' or lower(o.title) like '%flare%')"""
}
for name,q in queries.items():
    print('QUERY',name,flush=True)
    try:
        df=con.execute(q).fetchdf(); df.to_csv(f'{out}/{name}.csv',index=False); print(name,df.shape,flush=True); print(df.head(100).to_string(index=False),flush=True)
    except Exception as e: print('ERROR',name,e,flush=True)
