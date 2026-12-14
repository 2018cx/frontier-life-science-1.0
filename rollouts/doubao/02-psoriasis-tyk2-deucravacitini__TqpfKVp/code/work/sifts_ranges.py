import json, urllib.request, urllib.parse, time
lists={
 'JAK1':"4IVB 4IVC 4IVD 5KHW 5KHX 6N77 6N78 6N79 6N7A 6N7B 6N7C 6N7D 6RSB 6RSC 6RSD 6RSE 6RSH 6SM8 6SMB 6TPE 6TPF 5L04 5E1E 5WO4 6ELR 6GGH 6HZU 8S85 8EXJ".split(),
 'JAK2':"4F08 4F09 4FVP 4FVQ 4FVR 4GFM 4HGE 4IVA 4Z32 4ZIM 5AEP 5USY 5USZ 5UT0 5UT1 5UT2 5UT3 5UT4 5UT5 5UT6 5CF4 5CF5 5CF6 5CF8 5TQ3 5TQ4 5TQ5 5TQ6 5TQ7 5TQ8".split(),
 'JAK3':"3PJC 3ZC6 3ZEP 4HVD 4HVG 4HVH 4HVI 5LWM 5LWN 5TOZ 5TTS 5TTU 5TTV 5VO6 5W86 5WFJ 6NY4 7APF 7APG 7C3N 7Q6H 7UYV 8EXM 8RPN 9R5Z 6GL9 6GLA 6GLB 6HZV".split()}
jh2={'JAK1':(583,855),'JAK2':(545,809),'JAK3':(521,781)}
def get(ids):
    url='https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/'+urllib.parse.quote(','.join(ids).lower())
    for t in range(4):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=60) as r: return json.load(r)
        except Exception as e:
            last=e; time.sleep(2*(t+1))
    raise last
for gene,ids in lists.items():
    d=get(ids)
    lo,hi=jh2[gene]
    print('====',gene,'JH2 window',lo,hi)
    for pdb,blk in d.items():
        for acc,info in blk['UniProt'].items():
            for m in info['mappings']:
                us,ue=m['unp_start'],m['unp_end']
                if us<=lo+12 and ue>=hi-12:
                    print(pdb.upper(),acc,us,ue,'identity',m['identity'])
