import dns_patch,requests
for u in ['https://ftp.ncbi.nlm.nih.gov/pubchem/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Assay/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Assay/000501/']:
 r=requests.get(u,timeout=60); print('\n',u,r.status_code,len(r.content)); print(r.text[:2500])
