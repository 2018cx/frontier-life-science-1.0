import sys,requests,json,pandas as pd
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
rows=[]
for i in ['1F41','3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT','8YQD','9S94','9S95']:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/assembly/{i}/1',timeout=60).json(); a=d['rcsb_assembly_info']; p=d['pdbx_struct_assembly']
 rows.append({'pdb':i,'oligomeric_count':p.get('oligomeric_count'),'oligomeric_details':p.get('oligomeric_details'),'method_details':p.get('method_details'),'polymer_entity_instance_count':a.get('polymer_entity_instance_count'),'num_interfaces':a.get('num_interfaces'),'total_interface_residues':a.get('total_number_interface_residues'),'buried_surface_area_A2':a.get('total_assembly_buried_surface_area'),'nonpolymer_entity_instance_count':a.get('nonpolymer_entity_instance_count')})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/assembly_summary.tsv',sep='\t',index=False);print(df.to_string(index=False))
