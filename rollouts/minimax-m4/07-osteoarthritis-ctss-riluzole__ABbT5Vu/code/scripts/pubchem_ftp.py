import dns_patch,requests
for u in ['https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Assay/000000-000999/aid501/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Assay/000000-000999/']:
 r=requests.get(u,timeout=60); print(u,r.status_code,len(r.content),r.text[:3000]); open('/app/analysis/results/'+u.rstrip('/').split('/')[-1]+'.listing.html','wb').write(r.content)
