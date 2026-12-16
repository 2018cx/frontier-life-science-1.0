import dns_patch,requests,os
for heading in ['BioAssay Results','Biological Test Results','Chemical and Physical Properties','Names and Identifiers']:
 r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/5070/JSON',params={'heading':heading},timeout=120)
 print(heading,r.status_code,len(r.content),r.url,r.text[:200])
 open('/app/analysis/data/pubchem_AID501/'+heading.replace(' ','_')+'.json','wb').write(r.content)
