import requests,json
from pathlib import Path
out=Path('/app/analysis/structures/searches'); out.mkdir(exist_ok=True)
queries={
 'full_text_belzutifan':{'query':{'type':'terminal','service':'full_text','parameters':{'value':'belzutifan'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'full_text_PT2385':{'query':{'type':'terminal','service':'full_text','parameters':{'value':'PT2385'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'InChIKey_72Q':{'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_chem_comp_descriptor.InChIKey','operator':'exact_match','value':'LOMMPXLFBTZENJ-ZACQAIPSSA-N'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'InChIKey_79A':{'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_chem_comp_descriptor.InChIKey','operator':'exact_match','value':'ONBSHRSJOPSEGS-INIZCTEOSA-N'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
}
lines=[]
for name,q in queries.items():
 r=requests.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)},timeout=60); r.raise_for_status()
 (out/f'{name}.json').write_text(r.text)
 d=r.json(); line=f"{name} total_count {d.get('total_count')} ids {[x['identifier'] for x in d.get('result_set',[])]}"; lines.append(line); print(line)

(out/'summary.txt').write_text('\n'.join(lines)+'\n')
