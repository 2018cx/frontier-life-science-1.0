# Consolidated evidence output from fetched public files; no network dependencies
import json,pandas as pd,numpy as np
# 4OGY structural metrics from validated Python analysis
m={
 'pdb':'4OGY','resolution_A':2.1,'klkb1_chain':'A/B','fab_chains':'H/L and M/N',
 'contact_cutoff_A':4.5,'atom_pairs':724,'residue_pairs':121,'klkb1_unique_residues':42,'fab_unique_residues_in_four_chains':39,
 'catalytic_triad':{'His434_NE2_min_Fab_A':3.65,'Asp483_OD1_min_Fab_A':4.53,'Ser578_OG_min_Fab_A':3.90},
 'inhibitor_overlap':{'ligand_contact_residues_6O1S':28,'overlap_with_Fab_contacts_4OGY':20,'ligand_atoms_within_4.5A_Fab_after_superposition':52,'ligand_atoms_total':56,'min_distance_A':0.23},
 'validation':{'Rfree':0.221,'clashscore':1.17,'rama_outliers_percent':0.0,'RSRZ_outliers_percent':5.9}
}
# clinical trial values parsed from ClinicalTrials.gov posted results
ct=json.load(open('/app/data/raw/NCT02586805.json'))
o=ct['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
groups={g['id']:g['title'] for g in o['groups']};meas={x['groupId']:(float(x['value']),float(x['lowerLimit']),float(x['upperLimit'])) for x in o['classes'][0]['categories'][0]['measurements']}
print(json.dumps({'structure':m,'clinical_trial':{'outcome':o['title'],'groups':{groups[k]:v for k,v in meas.items()}}},indent=2))
