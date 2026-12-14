import json, urllib.request, concurrent.futures as cf

entries = sorted(r['identifier'] for r in json.load(open('/tmp/prmt5_hits.json'))['result_set'])
BASE='https://data.rcsb.org/rest/v1/core'

def get(url):
    for _ in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except Exception as e:
            err=e
    return {'_error':str(err)}

def entry_info(pdb):
    e=get(f'{BASE}/entry/{pdb}')
    title=e.get('struct',{}).get('title','')
    # polymer entities -> organism
    pe=e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[])
    orgs=set()
    for ent in pe[:6]:
        p=get(f'{BASE}/polymer_entity/{pdb}/{ent}')
        src=p.get('rcsb_entity_source_organism',[])
        for s in src:
            orgs.add(s.get('ncbi_scientific_name','?'))
    # find nonpolymer entities by probing entity ids beyond polymer count
    ligands=[]
    # entry container may list all entity ids under 'entry'? use rcsb_entry_container_identifiers
    allids=e.get('rcsb_entry_container_identifiers',{})
    cand=set()
    for k,v in allids.items():
        if isinstance(v,list) and k.endswith('entity_ids'):
            cand.update(v)
    # brute-probe a few entity numbers
    npoly=len(pe)
    for i in range(npoly+1, npoly+8):
        np=get(f'{BASE}/nonpolymer_entity/{pdb}/{i}')
        if '_error' not in np:
            cid=np.get('rcsb_nonpolymer_entity_container_identifiers',{}).get('nonpolymer_comp_id')
            nm=np.get('pdbx_entity_nonpoly',{}).get('name','')
            ligands.append((str(i),cid,nm))
    return pdb, title, sorted(orgs), ligands

out=[]
with cf.ThreadPoolExecutor(max_workers=6) as ex:
    for res in ex.map(entry_info, entries):
        out.append(res)
        pdb,title,orgs,lig=res
        print(pdb, '|', ';'.join(orgs)[:40], '|', [(c,n[:40]) for _,c,n in lig])
json.dump(out, open('/app/analysis/inputs/pdb_ligands.json','w'), indent=1)
