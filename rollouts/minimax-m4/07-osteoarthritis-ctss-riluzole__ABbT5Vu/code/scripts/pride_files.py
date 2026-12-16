import dns_patch,requests
urls=['https://www.ebi.ac.uk/pride/ws/archive/v2/files/byProject/PXD048053','https://www.ebi.ac.uk/pride/ws/archive/v3/files/byProject/PXD048053','https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD048053/files','https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD048053/files','https://www.ebi.ac.uk/pride/ws/archive/v2/files?accession=PXD048053']
for u in urls:
 r=requests.get(u,timeout=120); print(u,r.status_code,len(r.content),r.text[:300])
 if r.status_code==200 and len(r.content)>10: open('/app/analysis/data/PRIDE_PXD048053/files_'+str(len(r.content))+'.json','wb').write(r.content)
