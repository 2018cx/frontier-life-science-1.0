import concurrent.futures,json,urllib.parse,urllib.request

def fetch(item):
 label,svc,p,typ=item
 q={'query':{'type':'terminal','service':svc,'parameters':p},'return_type':typ,'request_options':{'paginate':{'start':0,'rows':100},'results_content_type':['experimental']}}
 url='https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(json.dumps(q))
 try:
  with urllib.request.urlopen(url,timeout=18) as r:
   data=r.read(); out=json.loads(data) if data else {}
  return label,r.status,out.get('total_count',0),[x['identifier'] for x in out.get('result_set',[])]
 except Exception as e: return label,str(e)

def attr(name,value):return {'attribute':name,'operator':'exact_match','value':value}
queries=[(v,'full_text',{'value':v},'entry') for v in ('F312del','Phe312del','ivacaftor')]+[('VX7','text',attr('rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','VX7'),'entry'),('CFTR','text',attr('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','P13569'),'polymer_entity')]
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor() as pool:
  for result in pool.map(fetch,queries):print(*result)
