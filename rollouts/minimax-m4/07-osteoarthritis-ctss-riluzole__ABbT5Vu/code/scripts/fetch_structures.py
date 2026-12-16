import dns_patch, requests, json, os
out='/app/analysis/structures'; os.makedirs(out,exist_ok=True)
# UniProt FASTA and JSON
for url,name in [('https://rest.uniprot.org/uniprotkb/P25774.fasta','CTSS_P25774.fasta'),('https://rest.uniprot.org/uniprotkb/P25774.json','CTSS_P25774.json')]:
 r=requests.get(url,timeout=60); print(name,r.status_code,len(r.content)); open(os.path.join(out,name),'wb').write(r.content)
# RCSB search by UniProt accession
query={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P25774"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":200},"results_content_type":["experimental"]}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=query,timeout=60); print('search',r.status_code,len(r.content)); open(os.path.join(out,'rcsb_search.json'),'wb').write(r.content)
print(r.text[:1000])
