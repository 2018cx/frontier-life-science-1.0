import sys,requests,json
sys.path.insert(0,'/app/analysis/scripts');from netutil import install_dns_map;install_dns_map()
url='https://search.rcsb.org/rcsbsearch/v2/query'
def text(attr,value):
 return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'exact_match','value':value}}
def run(name,nodes,logical='and'):
 q={'query':{'type':'group','logical_operator':logical,'nodes':nodes},'return_type':'entry','request_options':{'return_all_hits':True}}
 r=requests.post(url,json=q,timeout=180);print(name,r.status_code,len(r.content),r.text[:500].replace('\n',' '));open(f'/app/analysis/metadata/rcsb_{name}.json','wb').write(r.content)
 try:
  d=r.json();print('total',d.get('total_count'),'hits',len(d.get('result_set',[])),[x.get('identifier') for x in d.get('result_set',[])][:30])
 except Exception as e:print('json error',e)
run('nos2_uniprot',[text('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','P35228')])
run('gxr_ligand',[text('rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','GXR')])
run('nos2_and_gxr',[text('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','P35228'),text('rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','GXR')])
# Chemical component searches by InChIKey for free drug, dipropionate, and 17-monopropionate.
for name,inchikey in [('beclomethasone','YLRKCWUKRXWETM-UHFFFAOYSA-N'),('beclomethasone_dipropionate','FKIKUZRSAJXLPN-NRFANRHFSA-N'),('beclomethasone_17_monopropionate','OHYGPBKGZGRQKT-XGQKBEPLSA-N')]:
 q={'query':{'type':'terminal','service':'text_chem','parameters':{'attribute':'rcsb_chem_comp_container_identifiers.inchikey','operator':'exact_match','value':inchikey}},'return_type':'entry','request_options':{'return_all_hits':True}}
 r=requests.post(url,json=q,timeout=180);print(name,'inchikey',inchikey,r.status_code,len(r.content),r.text[:400].replace('\n',' '));open(f'/app/analysis/metadata/rcsb_{name}_inchikey.json','wb').write(r.content)
