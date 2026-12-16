import json,csv
# gnomAD constraints
kl=json.load(open('/app/analysis/raw/gnomad_KLKB1_constraint.json'))['data']['gene']['gnomad_constraint']
comp=json.load(open('/app/analysis/raw/gnomad_constraints_comparators.json'))['data']
rows=[]
for key,v in comp.items():
 g=v['gnomad_constraint']; rows.append((v['symbol'],g['oe_lof'],g['oe_lof_upper'],g['pLI'],g['mis_z'],g['oe_mis'],int(g['obs_lof']),g['exp_lof']))
rows.append(('KLKB1',kl['oe_lof'],kl['oe_lof_upper'],kl['pLI'],kl['mis_z'],kl['oe_mis'],int(kl['obs_lof']),kl['exp_lof']))
with open('/app/analysis/tables/gnomad_constraints.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['gene','oe_lof','loeuf_upper','pLI','mis_z','oe_mis','obs_lof','exp_lof']);
 for r in sorted(rows,key=lambda x:(x[0]!='KLKB1',x[0])):w.writerow(r)
# interface summary
x=json.load(open('/app/analysis/processed/interface_results.json'))
with open('/app/analysis/tables/antibody_interface.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['complex','resolution_A','contact_residue_pairs_4p5','antigen_contact_residues','fab_contact_residues','total_bsa_A2','H434_min_A','D483_min_A','S578_min_A'])
 res={'4OGX:A':2.4,'4OGY:A':2.1,'4OGY:B':2.1}
 for k,v in x.items():
  c=v['catalytic_triad_min_distance_to_fab'];w.writerow([k,res[k],v['atomic_pairs_4p5'],len(v['antigen_contact_residues_4p5']),len(v['fab_contact_residues_4p5']),round(v['bsa']['total_bsa'],1),round(c['434'],2),round(c['483'],2),round(c['578'],2)])
# clinvar summary
c=json.load(open('/app/analysis/processed/clinvar_summary.json'))['summary']['gene_stats']
with open('/app/analysis/tables/clinvar_primary.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['gene','primary_records','pathogenic_or_likely_pathogenic','VUS','benign_or_likely_benign','conditions_mention_angioedema','PLP_with_angioedema_condition'])
 for g,v in c.items():w.writerow([g,v['total_primary'],v['plp'],v['vus'],v['benign_lb'],v['hae_any'],v['hae_plp']])
