#!/usr/bin/env python3
import requests,json
q='''query($id:String!){ entry(entry_id:$id){
 rcsb_id
 pdbx_vrpt_summary_diffraction { DCC_R DCC_Rfree EDS_R EDS_res_high Fo_Fc_correlation Q_score data_completeness percent_RSRZ_outliers Wilson_B_estimate }
 pdbx_vrpt_summary_geometry { clashscore bonds_RMSZ angles_RMSZ percent_ramachandran_outliers percent_rotamer_outliers }
 nonpolymer_entities {
   pdbx_entity_nonpoly { comp_id name }
   nonpolymer_entity_instances {
     rcsb_id
     struct_asym { pdbx_PDB_id }
     rcsb_nonpolymer_instance_validation_score { type RSCC RSR Q_score average_occupancy completeness intermolecular_clashes mogul_bond_outliers mogul_angle_outliers mogul_bonds_RMSZ mogul_angles_RMSZ is_best_instance is_subject_of_investigation }
   }
 }
}}'''
r=requests.post('https://data.rcsb.org/graphql',json={'query':q,'variables':{'id':'8ZML'}},timeout=60)
print(r.status_code,len(r.content)); print(r.text[:20000]); open('/app/analysis/logs/rcsb_8ZML_validation_graphql.json','wb').write(r.content)
