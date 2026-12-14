import duckdb,os,json
con=duckdb.connect('/app/analysis/clinicaltrials.duckdb',read_only=True)
out='/app/analysis/trial_local'; os.makedirs(out,exist_ok=True)
def run(name,q):
 print('\nQUERY',name,flush=True)
 df=con.execute(q).fetchdf(); df.to_csv(f'{out}/{name}.csv',index=False); print(df.shape,flush=True); print(df.to_string(index=False)[:40000],flush=True)
 return df
cands=run('allopurinol_gout_studies',"""select distinct s.nct_id,s.brief_title,s.official_title,s.overall_status,s.enrollment,s.results_first_posted_date,d.allocation,d.masking,d.intervention_model
 from studies s join conditions c using(nct_id) join interventions i using(nct_id)
 left join designs d using(nct_id)
 where lower(c.name) like '%gout%' and lower(i.name) like '%allopurinol%'
 order by s.results_first_posted_date desc nulls last""")
outs=run('allopurinol_gout_relevant_outcomes',"""select distinct s.nct_id,s.brief_title,s.results_first_posted_date,o.id as outcome_id,o.outcome_type,o.title,o.description,o.time_frame,o.units,o.param_type,o.dispersion_type
 from studies s join conditions c using(nct_id) join interventions i using(nct_id) join outcomes o using(nct_id)
 where lower(c.name) like '%gout%' and lower(i.name) like '%allopurinol%'
 and (lower(o.title) like '%urate%' or lower(o.title) like '%uric acid%' or lower(o.title) like '%flare%' or lower(o.title) like '%ultrasound%' or lower(o.title) like '%toph%' or lower(o.title) like '%crystal%' or lower(o.description) like '%ultrasound%' or lower(o.description) like '%toph%' or lower(o.description) like '%crystal%' or lower(o.description) like '%oxypurinol%')
 order by s.nct_id,o.id""")
imaging=run('gout_imaging_outcomes',"""select distinct s.nct_id,s.brief_title,s.results_first_posted_date,o.id as outcome_id,o.outcome_type,o.title,o.description,o.time_frame
 from studies s join conditions c using(nct_id) join outcomes o using(nct_id)
 where lower(c.name) like '%gout%' and (lower(o.title) like '%ultrasound%' or lower(o.title) like '%toph%' or lower(o.title) like '%crystal%' or lower(o.title) like '%de ct%' or lower(o.description) like '%ultrasound%' or lower(o.description) like '%toph%' or lower(o.description) like '%crystal%')
 order by s.results_first_posted_date desc nulls last""")
run('allopurinol_title_studies',"""select nct_id,brief_title,official_title,overall_status,enrollment,results_first_posted_date from studies where lower(brief_title) like '%allopurinol%' or lower(official_title) like '%allopurinol%' order by nct_id""")
