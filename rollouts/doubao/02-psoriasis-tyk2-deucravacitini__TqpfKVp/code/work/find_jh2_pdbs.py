import json, urllib.request, time, concurrent.futures as cf
# entry lists from RCSB search (UniProt accessions)
lists={
 'JAK1':"10PI 3EYG 3EYH 47NH 4E4L 4E4N 4E5W 4EHZ 4EI4 4FK6 4GS0 4I5C 4IVB 4IVC 4IVD 4K6Z 4K77 4L00 4L01 5E1E 5HX8 5IXD 5IXI 5KHW 5KHX 5L04 5WO4 6AAH 6BBU 6C7Y 6DBN 6ELR 6GGH 6HZU 6N77 6N78 6N79 6N7A 6N7B 6N7C 6N7D 6RSB 6RSC 6RSD 6RSE 6RSH 6SM8 6SMB 6TPE 6TPF 6W8L 8EXJ 8S85".split(),
 'JAK2':"4F08 4F09 4FVP 4FVQ 4FVR 4GFM 4HGE 4IVA 4Z32 4ZIM 5AEP 5USY 5USZ 5UT0 5UT1 5UT2 5UT3 5UT4 5UT5 5UT6".split(),
 'JAK3':"1YVJ 3LXK 3LXL 3PJC 3ZC6 3ZEP 4HVD 4HVG 4HVH 4HVI 4I6Q 4QPS 4QT1 4RIO 4V0G 4Z16 5LWM 5LWN 5TOZ 5TTS 5TTU 5TTV 5VO6 5W86 5WFJ 6AAK 6DA4 6DB3 6DB4 6DUD 6GL9 6GLA 6GLB 6HZV 6NY4 7APF 7APG 7C3N 7Q6H 7UYV 8EXM 8RPN 9R5Z".split()}
def get(kind,key,tries=4):
    for i in range(tries):
        try:
            req=urllib.request.Request(f'https://data.rcsb.org/rest/v1/core/{kind}/{key}',headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=40) as r: return json.load(r)
        except Exception as e:
            last=e; time.sleep(1.2*(i+1))
    raise last
def info(t):
    gene,eid=t
    try:
        e=get('entry',eid)
        ids=e['rcsb_entry_container_identifiers'].get('polymer_entity_ids',[])
        for pe in ids:
            ped=get('polymer_entity',f'{eid}/{pe}')
            rng=ped.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_pos')
            desc=ped.get('rcsb_polymer_entity',{}).get('pdbx_description')
            if rng:
                lo,hi=[int(x) for x in rng[0].split('-')]
                return gene,eid,e['exptl'][0]['method'],e.get('rcsb_entry_info',{}).get('resolution_combined'),rng,desc
    except Exception as ex:
        return gene,eid,'ERR',repr(ex)[:60],None,None
    return gene,eid,None,None,None,None
tasks=[(g,e) for g,l in lists.items() for e in l]
with cf.ThreadPoolExecutor(max_workers=4) as ex:
    for r in ex.map(info,tasks):
        if r[2] and r[4]:
            print(r)
