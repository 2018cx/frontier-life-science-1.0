import json, urllib.request, time, concurrent.futures as cf
lists={
 'JAK1':"4IVB 4IVC 4IVD 5KHW 5KHX 6N77 6N78 6N79 6N7A 6N7B 6N7C 6N7D 6RSB 6RSC 6RSD 6RSE 6RSH 6SM8 6SMB 6TPE 6TPF 5L04 5E1E 5WO4 6ELR 6GGH 6HZU 8S85 8EXJ 4K6Z 4K77".split(),
 'JAK2':"4F08 4F09 4FVP 4FVQ 4FVR 4GFM 4HGE 4IVA 4Z32 4ZIM 5AEP 5USY 5USZ 5UT0 5UT1 5UT2 5UT3 5UT4 5UT5 5UT6".split(),
 'JAK3':"3PJC 3ZC6 3ZEP 4HVD 4HVG 4HVH 4HVI 5LWM 5LWN 5TOZ 5TTS 5TTU 5TTV 5VO6 5W86 5WFJ 6NY4 7APF 7APG 7C3N 7Q6H 7UYV 8EXM 8RPN 9R5Z 6GL9 6GLA 6GLB 6HZV".split()}
def one(t):
    gene,pdb=t
    try:
        req=urllib.request.Request(f'https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb.lower()}',headers={'User-Agent':'Mozilla/5.0'})
        d=json.load(urllib.request.urlopen(req,timeout=40))
        out=[]
        for acc,info in d[pdb.lower()]['UniProt'].items():
            for m in info['mappings']:
                out.append((acc,m['unp_start'],m['unp_end'],round(m['identity'],2)))
        return gene,pdb,out
    except Exception as e:
        return gene,pdb,[('ERR',repr(e)[:50])]
tasks=[(g,p) for g,l in lists.items() for p in l]
with cf.ThreadPoolExecutor(max_workers=4) as ex:
    res=list(ex.map(one,tasks))
for gene,pdb,out in sorted(res):
    print(gene,pdb,out)
