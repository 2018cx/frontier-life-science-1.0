import dns_patch,requests,json
q={"select":["*"],"collection":"bioactivity","where":{"ands":[{"cid":"5070"},{"aid":"501"}]},"order":["relevancescore,desc"],"start":1,"limit":100,"nullatbottom":1}
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/sdq/sdqagent.cgi',params={'infmt':'json','outfmt':'json','query':json.dumps(q,separators=(',',':'))},timeout=120)
print(r.status_code,len(r.content),r.url); print(r.text[:5000]); open('/app/analysis/data/pubchem_AID501/sdq_riluzole.json','wb').write(r.content)
