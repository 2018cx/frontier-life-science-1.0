import requests,json,time
ids=['4D1J','4FNS','6EUH','6TSH','7QQG','4UFM','3THD','4CU8','4DO5','8RZH','3TV8','3S5Y','3WF0','3WF2','3WF4','1R46','1R47']
def get(path):
 r=requests.get('https://data.rcsb.org/rest/v1/core/'+path,timeout=30); return r.json() if r.ok else {}
out={}
for pid in ids:
 e=get('entry/'+pid); meta=e.get('struct',{}); ex=e.get('exptl',[{}])[0]; res=e.get('rcsb_entry_info',{}).get('resolution_combined')
 polymers=[]
 for x in e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]):
  p=get('polymer_entity/%s/%s'%(pid,x)); polymers.append({'id':x,'name':p.get('rcsb_polymer_entity',{}).get('pdbx_description'),'org':[o.get('scientific_name') for o in p.get('rcsb_entity_source_organism',[])],'seqlen':len(p.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','').replace('\n',''))})
 ligs=[]
 for x in e.get('rcsb_entry_container_identifiers',{}).get('nonpolymer_entity_ids',[]):
  n=get('nonpolymer_entity/%s/%s'%(pid,x)); ligs.append({'id':x,'comp':n.get('pdbx_entity_nonpoly',{}).get('comp_id'),'name':n.get('pdbx_entity_nonpoly',{}).get('name')})
 out[pid]={'title':meta.get('title'),'date':meta.get('pdbx_deposit_date'),'resolution':res,'method':ex.get('method'),'polymers':polymers,'ligands':ligs}
 print(pid,meta.get('title'),'|',res,'|',polymers,'|',[(q['comp'],q['name']) for q in ligs])
 time.sleep(.1)
json.dump(out,open('/app/analysis/pdb_candidates.json','w'),indent=2)
