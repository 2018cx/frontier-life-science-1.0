import json,sys
sys.path.insert(0,'/app/analysis/scripts')
import netfetch
import requests
queries={
 'bms':{"query":{"type":"terminal","service":"full_text","parameters":{"value":"BMS-986165"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}},
 'cid':{"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_chem_comp_container_identifiers.pubchem_cid","operator":"equals","value":134821691}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}},
 'smiles':{"query":{"type":"terminal","service":"chemical","parameters":{"value":"[2H]C([2H])([2H])NC(=O)C1=NN=C(C=C1NC2=CC=CC(=C2OC)C3=NN(C=N3)C)NC(=O)C4CC4","type":"descriptor","descriptor_type":"SMILES","match_type":"sub-struct-graph-relaxed-stereo"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}},
}
for name,q in queries.items():
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
 print(name,r.status_code,r.text[:10000])
