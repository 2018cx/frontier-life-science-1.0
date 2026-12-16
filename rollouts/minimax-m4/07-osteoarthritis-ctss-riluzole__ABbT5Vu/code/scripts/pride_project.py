import dns_patch,requests,json,os
acc='PXD048053'; out='/app/analysis/data/PRIDE_'+acc; os.makedirs(out,exist_ok=True)
for url,name in [(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}','project.json'),(f'https://www.ebi.ac.uk/pride/ws/archive/v2/files/byProject?accession={acc}','files.json')]:
 r=requests.get(url,timeout=120); print(url,r.status_code,len(r.content)); open(os.path.join(out,name),'wb').write(r.content); print(r.text[:3000])
