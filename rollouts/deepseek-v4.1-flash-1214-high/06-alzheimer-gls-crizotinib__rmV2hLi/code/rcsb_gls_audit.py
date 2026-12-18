import requests,json,pandas as pd
qres=json.load(open('/app/analysis/output/rcsb_GLS_O94925.json'));ids=[x['identifier'] for x in qres['result_set']]
# GraphQL in two batches to stay compact
allentries=[]
for pos in range(0,len(ids),25):
 part=ids[pos:pos+25]
 query='''{ entries(entry_ids: [%s]) { rcsb_id struct { title } nonpolymer_entities { nonpolymer_comp { chem_comp { id name } rcsb_chem_comp_descriptor { InChIKey } } } } }'''%','.join('"'+x+'"' for x in part)
 r=requests.post('https://data.rcsb.org/graphql',json={'query':query},timeout=60);r.raise_for_status();allentries+=r.json()['data']['entries']
json.dump(allentries,open('/app/analysis/output/GLS_O94925_ligand_audit.json','w'),indent=2)
rows=[]
for e in allentries:
 comps=[]
 for ne in e.get('nonpolymer_entities') or []:
  np=ne.get('nonpolymer_comp') or {};c=np.get('chem_comp') or {}
  if c:comps.append((c.get('id',''),c.get('name',''),(np.get('rcsb_chem_comp_descriptor') or {}).get('InChIKey','') or ''))
 rows.append({'pdb':e['rcsb_id'],'title':e.get('struct',{}).get('title',''),'nonwater_components':';'.join(f'{a}:{b}' for a,b,d in comps if a!='HOH'),'crizotinib_connectivity_match':';'.join(a for a,b,d in comps if d[:14]=='KTEIFNKAUNYNJU')})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/output/GLS_O94925_PDB_inventory.tsv',sep='\t',index=False)
hits=df[df.crizotinib_connectivity_match.ne('')]
print('entries',len(df),'crizotinib InChI connectivity-block hits',len(hits));print(df.sort_values('pdb').to_string(index=False))
