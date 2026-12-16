import sys,json,requests,time,os,re
sys.path.insert(0,'/app/analysis/scripts'); from netutil import install_dns_map; install_dns_map()
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
os.makedirs('/app/analysis/metadata/pubchem_assays',exist_ok=True)
for cid in [20469,21700]:
    aids=json.load(open(f'/app/analysis/metadata/pubchem_{cid}_aids.json'))['InformationList']['Information'][0]['AID']
    summaries=[]
    for i in range(0,len(aids),50):
        chunk=aids[i:i+50]
        r=requests.get(f'{base}/assay/aid/'+','.join(map(str,chunk))+'/summary/JSON',timeout=180)
        if not r.ok:
            print('FAIL',cid,i,r.status_code,r.text[:200]); continue
        summaries += r.json()['AssaySummaries']['AssaySummary']
        print(cid,'summaries',len(summaries),'/',len(aids))
        time.sleep(.35)
    json.dump(summaries,open(f'/app/analysis/metadata/pubchem_assays/cid{cid}_summaries.json','w'),indent=2)
    hits=[]
    for a in summaries:
        text=' '.join([str(a.get('Name',''))]+[str(x) for x in a.get('Description',[])]+[str(x) for x in a.get('Comment',[])])
        if re.search(r'NOS2|nitric oxide synthase|inducible nitric|iNOS',text,re.I) or '4843' in json.dumps(a):
            hits.append(a)
    print(cid,'NOS2 text/target hits',len(hits))
    for a in hits:
        print('AID',a.get('AID'),'name',a.get('Name'),'target',a.get('Target'))
        print(' desc',' '.join(a.get('Description',[]))[:700].replace('\n',' '))
    json.dump(hits,open(f'/app/analysis/metadata/pubchem_assays/cid{cid}_nos2_hits.json','w'),indent=2)
