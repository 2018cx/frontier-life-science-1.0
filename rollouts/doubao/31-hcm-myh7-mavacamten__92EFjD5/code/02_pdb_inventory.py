import json, requests, time
ids = ['2FXM','2FXO','31GY','31GZ','37OA','37PY','37QC','3DTP','4DB1','4P7H','4PA0','4XA1','4XA3','4XA4','4XA6','5CHX','5CJ0','5CJ1','5CJ4','5TBY','5WJ7','5WJB','5WLQ','5WLZ','5WME','6PF2','6PFP','8ACT','8EFD','8EFE','8EFH','8EFI','8ENC','8G4L','8ZB7','8ZI9','9GZ1','9GZ2','9HTF','9HTG','9I8P','9TPJ','9TPK','9TPL','9YOP','9YP4','9YP9','9YR7','9YRG','9YRH']
S=requests.Session(); rows={}
for i in ids:
    try:
        e=S.get(f"https://data.rcsb.org/rest/v1/core/entry/{i}",timeout=30).json()
        time.sleep(0.12)
        title=e.get('struct',{}).get('title','')
        meth=e.get('exptl',[{}])[0].get('method')
        res=e.get('rcsb_entry_info',{}).get('resolution_combined')
        npe=e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[])
        rows[i]={'title':title,'method':meth,'res':res,'n_entities':len(e.get('rcsb_entry_container_identifiers',{}).get('entity_ids',[]))}
    except Exception as ex:
        rows[i]={'error':str(ex)}
json.dump(rows,open('/app/data/rcsb/p12883_entry_inventory.json','w'),indent=1)
for i,r in rows.items():
    if 'error' in r: print(i,'ERR',r['error']); continue
    print(f"{i:6} {str(r['res']):>8} {r['method'][:18]:18} {r['title'][:95]}")
