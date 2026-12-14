import json, urllib.request, time
ids=open('/app/analysis/data/braf_pdb_ids.txt').read().split()
def gql(ids, offset):
    parts=[]
    for i,e in enumerate(ids):
        parts.append('g%d: entry(entry_id:"%s"){nonpolymer_entities{rcsb_nonpolymer_entity_container_identifiers{nonpolymer_comp_id}} polymer_entities{rcsb_polymer_entity{pdbx_mutation}} struct{title}}'%(offset+i,e))
    return 'query{'+','.join(parts)+'}'
out={}
for k in range(0,len(ids),30):
    chunk=ids[k:k+30]
    req=urllib.request.Request('https://data.rcsb.org/graphql', data=json.dumps({'query':gql(chunk,k)}).encode(),
        headers={'Content-Type':'application/json'})
    ok=False
    for a in range(6):
        try:
            r=json.load(urllib.request.urlopen(req,timeout=90))
            if 'data' in r: out.update(r['data']); ok=True; break
            print('graphql error:', str(r)[:200])
        except Exception as ex:
            print('retry',k,type(ex).__name__,str(ex)[:60])
        time.sleep(2+a)
    if not ok: raise SystemExit('failed batch %d'%k)
json.dump(out, open('/app/analysis/data/braf_entries_graphql.json','w'))
rows=[]
for k,e in enumerate(ids):
    rec=out.get('g%d'%k)
    if not rec: continue
    comps=sorted({c['rcsb_nonpolymer_entity_container_identifiers']['nonpolymer_comp_id']
                  for c in (rec.get('nonpolymer_entities') or []) if c.get('rcsb_nonpolymer_entity_container_identifiers')})
    muts=[pe['rcsb_polymer_entity'].get('pdbx_mutation') for pe in (rec.get('polymer_entities') or []) if pe.get('rcsb_polymer_entity')]
    rows.append((e, rec.get('struct',{}).get('title',''), comps, muts))
vem=[r for r in rows if '032' in r[2]]
print('BRAF entries total:', len(rows))
print('entries containing CCD 032 (vemurafenib):', len(vem))
for e,t,c,m in vem: print('-', e, '|', t, '| mutation:', m)
print('\nentries whose polymer annotation mentions residue 600:')
for e,t,c,m in rows:
    if any('600' in str(x) for x in m): print('-', e, '|', m, '| ligands:', c[:8])
json.dump(rows, open('/app/analysis/data/braf_structure_table.json','w'))
